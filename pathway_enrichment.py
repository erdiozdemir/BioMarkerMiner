import requests
import pandas as pd

ENRICHR_ADD = "https://maayanlab.cloud/Enrichr/addList"
ENRICHR_ENRICH = "https://maayanlab.cloud/Enrichr/enrich"

def run_pathway_enrichment(genes, library="KEGG_2021_Human", top_n=10):

    gene_str = "\n".join(genes)

    payload = {
        "list": (None, gene_str),
        "description": (None, "BioMarkerMiner gene list")
    }

    r = requests.post(ENRICHR_ADD, files=payload)
    if not r.ok:
        print("❌ Enrichr gene upload failed")
        return None

    user_list_id = r.json()["userListId"]

    params = {
        "userListId": user_list_id,
        "backgroundType": library
    }

    r = requests.get(ENRICHR_ENRICH, params=params)

    data = r.json()[library]

    rows = []
    for item in data[:top_n]:
        rows.append({
            "pathway": item[1],
            "pvalue": item[2],
            "combined_score": item[4]
        })

    df = pd.DataFrame(rows)

    print("\nTop Enriched Pathways:")
    print(df)

    return df