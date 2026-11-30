"""Online metabolite and chemical identification module for PyMSIViz.

Connects to public scientific REST APIs (PubChem PUG REST) to identify candidate
molecules, formulas, and lipids for target m/z values, with automatic mass defect
and adduct calculation ([M+H]+, [M+Na]+, [M-H]-, etc.).
Uses only Python standard library (urllib.request, json). Zero external dependencies.

Author: Betül Karabudak
License: MIT
"""

from __future__ import annotations

import json
import urllib.request
from typing import List, Dict, Any, Optional

# Standard monoisotopic adduct masses (Da)
ADDUCTS_POS = {
    "[M+H]+": 1.007276,
    "[M+Na]+": 22.989218,
    "[M+K]+": 38.963158,
    "[M+NH4]+": 18.033823,
    "[M]+": 0.0,
}

ADDUCTS_NEG = {
    "[M-H]-": -1.007276,
    "[M+Cl]-": 34.969402,
    "[M+HCOO]-": 44.998201,
    "[M+CH3COO]-": 59.013851,
    "[M]-": 0.0,
}


def search_pubchem_by_exact_mass(
    exact_mass: float,
    tol_da: float = 0.05,
    max_records: int = 15
) -> List[Dict[str, Any]]:
    """Query PubChem PUG REST API for compounds matching monoisotopic mass range."""
    results = []
    if exact_mass <= 10.0:
        return results

    min_m = max(0.001, exact_mass - tol_da)
    max_m = exact_mass + tol_da

    # Official PubChem PUG REST monoisotopic mass range endpoint
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/monoisotopic_mass/range/{min_m:.4f}/{max_m:.4f}/cids/JSON"
    req = urllib.request.Request(
        url,
        headers={"User-Agent": "PyMSIViz/2.0.1 (Mass Spectrometry Imaging Analysis Tool; academic use)"}
    )

    try:
        with urllib.request.urlopen(req, timeout=10) as response:
            if response.status != 200:
                return results
            data = json.loads(response.read().decode("utf-8"))
            cids = data.get("IdentifierList", {}).get("CID", [])
            if not cids:
                return results
            cids = cids[:max_records]

            # Fetch compound properties for top CIDs
            cid_str = ",".join(str(c) for c in cids)
            prop_url = (
                f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid_str}/"
                f"property/Title,MolecularFormula,ExactMass,InChIKey/JSON"
            )
            prop_req = urllib.request.Request(
                prop_url,
                headers={"User-Agent": "PyMSIViz/2.0.1 (Mass Spectrometry Imaging Analysis Tool; academic use)"}
            )
            with urllib.request.urlopen(prop_req, timeout=10) as prop_resp:
                if prop_resp.status == 200:
                    prop_data = json.loads(prop_resp.read().decode("utf-8"))
                    props = prop_data.get("PropertyTable", {}).get("Properties", [])
                    for p in props:
                        cid = p.get("CID")
                        name = p.get("Title") or f"CID {cid}"
                        formula = p.get("MolecularFormula", "")
                        em = float(p.get("ExactMass", 0.0) or 0.0)
                        
                        # Infer compound class
                        category = "Metabolite / Chemical"
                        name_lower = name.lower()
                        if any(lp in name_lower for lp in ["phospho", "phosphatidyl", "choline", "ethanolamine", "glycerol", "sphingo", "ceramide", "acid", "lipid", "palmitoyl", "oleoyl", "stearoyl"]):
                            category = "Lipid / Phospholipid"
                        elif any(pt in name_lower for pt in ["peptide", "peptid", "insulin", "glucagon", "angiotensin"]):
                            category = "Peptide / Protein fragment"

                        results.append({
                            "database": "PubChem",
                            "id": f"CID:{cid}",
                            "name": name,
                            "formula": formula,
                            "exact_mass": em,
                            "inchikey": p.get("InChIKey", ""),
                            "category": category,
                            "url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}"
                        })
    except Exception:
        pass

    return results


def parse_marker_entry(marker_mz: float, marker_data: Any) -> Dict[str, Any]:
    """Normalize marker representation across string descriptions and structured dictionaries."""
    if isinstance(marker_data, dict):
        name = marker_data.get("name", f"Marker {marker_mz:.2f}")
        formula = marker_data.get("formula", "")
        adduct = marker_data.get("adduct", "Direct Match")
        theor_mz = float(marker_data.get("theor_mz", marker_mz))
        cat = marker_data.get("class", marker_data.get("category", "Sample Specific Marker"))
        return {
            "name": name,
            "formula": formula,
            "adduct": adduct,
            "theor_mz": theor_mz,
            "class": cat,
        }
    else:
        s = str(marker_data)
        adduct = "Direct Match"
        for add in ["[M+H]+", "[M+Na]+", "[M+K]+", "[M-H]-", "[M+Cl]-", "[M+HCOO]-", "[M]+", "[M]-"]:
            if add in s:
                adduct = add
                break
        return {
            "name": s,
            "formula": "Sample Marker",
            "adduct": adduct,
            "theor_mz": float(marker_mz),
            "class": "Validated Sample Marker",
        }


def identify_mz_online(
    mz: float,
    tol_da: float = 0.05,
    polarity: str = "positive",
    sample_context: Optional[Dict[str, Any]] = None
) -> List[Dict[str, Any]]:
    """Master search querying public chemical databases and local imzML sample context."""
    pol_clean = "positive" if "pos" in polarity.lower() else "negative"
    adduct_dict = ADDUCTS_POS if pol_clean == "positive" else ADDUCTS_NEG
    all_hits = []
    has_sample_match = False

    # 1. Match against known sample context markers extracted from imzML header
    if sample_context and "markers" in sample_context:
        sample_name = sample_context.get("sample_name", "imzML Dataset")
        for marker_mz, raw_data in sample_context["markers"].items():
            diff = abs(mz - marker_mz)
            # Precise tolerance matching (within requested tolerance or at most ±0.08 Da)
            match_tol = max(tol_da, 0.05)
            if diff <= match_tol:
                ppm_err = ((mz - marker_mz) / marker_mz * 1e6) if marker_mz > 0 else 0.0
                m_info = parse_marker_entry(marker_mz, raw_data)
                all_hits.append({
                    "database": "imzML Context",
                    "id": "EXP-MATCH",
                    "name": f"🎯 {m_info['name']}",
                    "formula": m_info["formula"] or sample_context.get("expected_classes", "Sample Marker"),
                    "adduct": m_info["adduct"],
                    "exact_mass": round(m_info["theor_mz"], 4),
                    "theor_mz": round(m_info["theor_mz"], 4),
                    "ppm_error": round(ppm_err, 1),
                    "category": f"🎯 {m_info['class']} ({sample_name})",
                    "url": ""
                })
                has_sample_match = True

    # For high molecular weights (> 1100 Da, such as glycans and peptides):
    # PubChem small-molecule exact-mass endpoint contains only random synthetic chemicals / industrial patents.
    # Searching PubChem for 1419 Da floods the user with irrelevant synthetic noise.
    # Specialized high-mass queries should use METASPACE / UniProt via the 1-click web links.
    if mz > 1100.0:
        return all_hits

    # 2. Priority adducts to check in PubChem for small molecules and lipids (<= 1100 Da)
    priority_adducts = ["[M+H]+", "[M+Na]+"] if pol_clean == "positive" else ["[M-H]-", "[M+HCOO]-"]

    # If we already have a direct sample match, only fetch at most 2 external candidates total
    max_external_hits = 2 if has_sample_match else 4
    external_count = 0

    for adduct in priority_adducts:
        if external_count >= max_external_hits:
            break
        delta = adduct_dict.get(adduct, 0.0)
        neutral_mass = mz - delta
        if neutral_mass <= 10.0:
            continue

        raw_hits = search_pubchem_by_exact_mass(neutral_mass, tol_da=min(tol_da, 0.05), max_records=3)
        for h in raw_hits:
            em = h["exact_mass"]
            theor_mz = em + delta
            ppm_err = ((mz - theor_mz) / theor_mz * 1e6) if theor_mz > 0 else 0.0

            # Filter out low-accuracy hits (> 35 ppm)
            if abs(ppm_err) > 35.0:
                continue

            cat = h["category"]
            if sample_context:
                tt = sample_context.get("tissue_type", "")
                if "Plant" in tt and ("metabolite" in cat.lower() or "chemical" in cat.lower()):
                    cat = "🌿 Plant Metabolite (Tissue-Relevant)"
                elif any(k in tt for k in ["Ocular", "Bladder", "Colon"]) and "lipid" in cat.lower():
                    cat = "🧬 Membrane Lipid (Tissue-Relevant)"
                elif "Pancreas" in tt and ("peptide" in cat.lower() or "protein" in cat.lower()):
                    cat = "🧬 Pancreatic Peptide (Tissue-Relevant)"

            all_hits.append({
                "database": h["database"],
                "id": h["id"],
                "name": h["name"],
                "formula": h["formula"],
                "adduct": adduct,
                "exact_mass": em,
                "theor_mz": round(theor_mz, 4),
                "ppm_error": round(ppm_err, 1),
                "category": cat,
                "url": h["url"]
            })
            external_count += 1
            if external_count >= max_external_hits:
                break

    # Sort results: Direct sample matches first (score -1000), then absolute ppm error
    all_hits.sort(key=lambda x: -1000.0 if str(x.get("id")) == "EXP-MATCH" else abs(x.get("ppm_error", 999.0)))
    return all_hits
