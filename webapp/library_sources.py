"""Fetch screening libraries from free public databases (no API key).

Currently: ChEMBL REST (approved drugs / repurposing). Returns the same
{name, smiles} entry format that screening.parse_library produces, so fetched
libraries flow through the existing prep -> dock -> rank pipeline unchanged.
"""

import json
import time
import urllib.parse
import urllib.request

CHEMBL_BASE = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
USER_AGENT = "autodock-vina-gui/1.0 (research use)"


def _get_json(url, timeout=30):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def _largest_fragment(smiles):
    """Drop counter-ions / salts: keep the longest dotted component."""
    if "." in smiles:
        return max(smiles.split("."), key=len)
    return smiles


def fetch_chembl_approved(limit=200, name_contains=None, max_mw=600.0,
                          max_phase=4, page_size=200):
    """Fetch approved small-molecule drugs from ChEMBL.

    Returns (entries, meta). entries = [{name, smiles, chembl_id}].
    meta = {available, fetched, max_phase}.
    """
    limit = max(1, min(int(limit), 1000))
    params = {
        "max_phase": max_phase,
        "molecule_type": "Small molecule",
        "limit": min(page_size, limit),
        "format": "json",
    }
    if name_contains:
        params["pref_name__icontains"] = name_contains
    url = CHEMBL_BASE + "?" + urllib.parse.urlencode(params)

    entries = []
    seen = set()
    available = None
    while url and len(entries) < limit:
        data = _get_json(url)
        if available is None:
            available = data.get("page_meta", {}).get("total_count")
        for m in data.get("molecules", []):
            structs = m.get("molecule_structures") or {}
            smiles = structs.get("canonical_smiles")
            if not smiles:
                continue
            props = m.get("molecule_properties") or {}
            mw = props.get("full_mwt")
            try:
                if mw is not None and float(mw) > max_mw:
                    continue
            except (TypeError, ValueError):
                pass
            cid = m.get("molecule_chembl_id")
            if cid in seen:
                continue
            seen.add(cid)
            smiles = _largest_fragment(smiles)
            name = (m.get("pref_name") or cid or "").strip()
            entries.append({"name": name, "smiles": smiles, "chembl_id": cid})
            if len(entries) >= limit:
                break

        nxt = data.get("page_meta", {}).get("next")
        url = ("https://www.ebi.ac.uk" + nxt) if nxt else None
        if url:
            time.sleep(0.2)  # be polite to the public API

    meta = {"available": available, "fetched": len(entries), "max_phase": max_phase}
    return entries, meta
