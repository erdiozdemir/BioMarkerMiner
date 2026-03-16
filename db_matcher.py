"""
Step 4 – Database Matcher
Cross-references extracted gene/chemical names against:
  • NCBI Gene  (via Biopython Entrez)
  • UniProt    (via REST API)
  • ClinVar    (via Biopython Entrez)
"""

import time
import re
import requests
from collections import Counter
from Bio import Entrez

Entrez.email = "erdi.ozdemrr@gmail.com"
Entrez.tool = "BioMarkerMiner"

_UNIPROT_URL = "https://rest.uniprot.org/uniprotkb/search"
_REQUEST_DELAY = 0.4   # seconds between NCBI calls (rate limit: 3/s)


# ──────────────────────────────────────────────────────────────────────────────
# Internal helpers
# ──────────────────────────────────────────────────────────────────────────────

def _ncbi_gene_id(gene_name: str) -> str | None:
    """Return the first NCBI Gene ID for *gene_name*, or None if not found."""
    try:
        handle = Entrez.esearch(db="gene", term=f"{gene_name}[Gene Name] AND Homo sapiens[Organism]")
        result = Entrez.read(handle)
        handle.close()
        time.sleep(_REQUEST_DELAY)
        ids = result.get("IdList", [])
        return ids[0] if ids else None
    except Exception as exc:
        print(f"[DB] NCBI Gene lookup failed for '{gene_name}': {exc}")
        return None


def _uniprot_id(gene_name: str) -> str | None:
    """Return the first UniProt accession for the human protein encoded by *gene_name*."""
    try:
        # Quote gene name to prevent it being parsed as a boolean operator
        safe_name = f'"{gene_name}"' if re.search(r'\s', gene_name) else gene_name
        params = {
            "query": f"gene:{safe_name} AND organism_id:9606 AND reviewed:true",
            "fields": "accession,gene_names",
            "format": "json",
            "size": 1,
        }
        resp = requests.get(_UNIPROT_URL, params=params, timeout=10)
        resp.raise_for_status()
        results = resp.json().get("results", [])
        if results:
            return results[0]["primaryAccession"]
    except Exception as exc:
        print(f"[DB] UniProt lookup failed for '{gene_name}': {exc}")
    return None


def _clinvar_count(gene_name: str) -> int:
    """Return the number of ClinVar variants associated with *gene_name*."""
    try:
        handle = Entrez.esearch(db="clinvar", term=f"{gene_name}[gene]")
        result = Entrez.read(handle)
        handle.close()
        time.sleep(_REQUEST_DELAY)
        return int(result.get("Count", 0))
    except Exception as exc:
        print(f"[DB] ClinVar lookup failed for '{gene_name}': {exc}")
        return 0


# ──────────────────────────────────────────────────────────────────────────────
# Public API
# ──────────────────────────────────────────────────────────────────────────────

def match_entities(entity_counts: Counter, top_n: int = 30) -> list[dict]:
    """
    Look up the top-*top_n* entities in biological databases.

    Args:
        entity_counts: Counter from ner_extractor.extract_genes().
        top_n:         How many top entities to query (limits API calls).

    Returns:
        List of dicts with keys:
          gene, frequency, ncbi_gene_id, uniprot_id, clinvar_count, disease_relevance
    """
    top_entities = entity_counts.most_common(top_n)
    max_clinvar = 1  # avoid division-by-zero; updated below
    records = []

    # Reserved words / boolean operators that would break API query syntax
    _SKIP = {"AND", "OR", "NOT", "FOR", "NOR", "BUT", "THE", "WITH",
             "FROM", "THAN", "INTO", "SUCH", "BOTH", "WHEN", "ALSO"}

    print(f"[DB] Querying databases for top {len(top_entities)} entities…")

    for i, (name, freq) in enumerate(top_entities, 1):
        # --- Safety guard: skip reserved words and very short tokens ---
        if name.upper() in _SKIP or len(name) < 3:
            print(f"  [{i}/{len(top_entities)}] Skipping '{name}' (reserved/too short)")
            continue

        print(f"  [{i}/{len(top_entities)}] {name} (freq={freq})")

        ncbi_id  = _ncbi_gene_id(name)
        uniprot  = _uniprot_id(name) if ncbi_id else None   # skip if not a real gene
        clinvar  = _clinvar_count(name) if ncbi_id else 0

        records.append({
            "gene":           name,
            "frequency":      freq,
            "ncbi_gene_id":   ncbi_id  or "N/A",
            "uniprot_id":     uniprot  or "N/A",
            "clinvar_count":  clinvar,
            # disease_relevance = normalised ClinVar count (filled in scorer)
            "disease_relevance": clinvar,
        })

        if clinvar > max_clinvar:
            max_clinvar = clinvar

    print(f"[DB] Database matching complete. Records: {len(records)}")
    return records


if __name__ == "__main__":
    from collections import Counter
    test_counts = Counter({"TP53": 15, "BRCA1": 12, "AFP": 8, "VEGFA": 6, "MYC": 5})
    results = match_entities(test_counts, top_n=5)
    for r in results:
        print(r)
