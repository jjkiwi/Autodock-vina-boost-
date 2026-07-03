"""Novelty check via PubMed (NCBI E-utilities, no API key).

For each screening hit we count how many PubMed papers co-mention the compound
together with the target (GDF11 by default). Zero co-mentions => candidate
"white spot"; many => the interaction is already studied. This is the filter
that operationalises "discover blank spots".
"""

import json
import time
import urllib.parse
import urllib.request

ESEARCH = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
USER_AGENT = "autodock-vina-gui/1.0 (research use)"

# default target context (GDF11). Extra synonyms broaden recall.
DEFAULT_TERMS = ["GDF11", '"growth differentiation factor 11"', "BMP11"]


def _esearch_count(term, timeout=20):
    params = {"db": "pubmed", "retmode": "json", "term": term}
    url = ESEARCH + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    return int(data["esearchresult"]["count"])


def pubmed_novelty(compound_name, target_terms=None):
    """Return dict(count, novel, query, url, error?) for one compound."""
    name = (compound_name or "").strip()
    if not name or name.lower().startswith(("lig_", "mol_", "chembl")):
        # generic / placeholder name -> can't assess by name
        return {"count": None, "novel": None, "error": "brak nazwy do oceny"}

    terms = target_terms or DEFAULT_TERMS
    context = " OR ".join(terms)
    query = f'"{name}" AND ({context})'
    try:
        count = _esearch_count(query)
    except Exception as e:  # noqa: BLE001
        return {"count": None, "novel": None, "error": str(e)}

    human_url = "https://pubmed.ncbi.nlm.nih.gov/?term=" + urllib.parse.quote(query)
    return {"count": count, "novel": count == 0, "query": query, "url": human_url}


def annotate_hits(hits, target_terms=None, delay=0.34, progress=None):
    """Run the novelty check over a list of hits (each with 'name').

    Mutates/returns {index: result}. `delay` respects PubMed's ~3 req/s limit.
    `progress` is an optional callable(done, total).
    """
    results = {}
    total = len(hits)
    for i, h in enumerate(hits):
        results[h["index"]] = pubmed_novelty(h.get("name"), target_terms)
        if progress:
            progress(i + 1, total)
        if i + 1 < total:
            time.sleep(delay)
    return results
