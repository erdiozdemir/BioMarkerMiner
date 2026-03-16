"""
Step 1 – PubMed Article Fetcher
Uses Biopython Entrez to search PubMed and retrieve abstracts.
"""

from Bio import Entrez, Medline
import time

# NCBI requires a registered e-mail address
Entrez.email = "erdi.ozdemrr@gmail.com"
Entrez.tool = "BioMarkerMiner"


def fetch_articles(query: str, max_results: int = 100) -> list[str]:
    """
    Search PubMed for *query* and return a list of abstract texts.

    Args:
        query:       PubMed search term (e.g. "hepatocellular carcinoma").
        max_results: Maximum number of records to retrieve.

    Returns:
        List of abstract strings (empty abstracts are skipped).
    """
    print(f"[Fetcher] Searching PubMed for: '{query}' (max {max_results} articles)…")

    # 1. Search – get a list of PubMed IDs
    handle = Entrez.esearch(db="pubmed", term=query, retmax=max_results, usehistory="y")
    search_results = Entrez.read(handle)
    handle.close()

    count = int(search_results["Count"])
    print(f"[Fetcher] Total records found: {count}. Fetching up to {max_results}…")

    if count == 0:
        print("[Fetcher] No results found.")
        return []

    # 2. Fetch – retrieve full records in MEDLINE format
    handle = Entrez.efetch(
        db="pubmed",
        rettype="medline",
        retmode="text",
        retstart=0,
        retmax=max_results,
        webenv=search_results["WebEnv"],
        query_key=search_results["QueryKey"],
    )
    records = list(Medline.parse(handle))
    handle.close()

    # Respect NCBI rate limit (max 3 req/s without API key)
    time.sleep(0.4)

    abstracts = []
    for rec in records:
        abstract = rec.get("AB", "").strip()
        if abstract:
            abstracts.append(abstract)

    print(f"[Fetcher] Abstracts with text: {len(abstracts)}")
    return abstracts


if __name__ == "__main__":
    results = fetch_articles("hepatocellular carcinoma", max_results=10)
    for i, ab in enumerate(results[:3], 1):
        print(f"\n--- Abstract {i} ---\n{ab[:300]}…")
