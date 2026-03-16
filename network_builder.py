import requests
import networkx as nx
from pyvis.network import Network

def validate_genes_with_ncbi(genes):

    valid_genes = []

    for gene in genes:

        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"

        params = {
            "db": "gene",
            "term": f"{gene}[sym] AND Homo sapiens[orgn]",
            "retmode": "json"
        }

        r = requests.get(url, params=params)
        data = r.json()

        if data["esearchresult"]["count"] != "0":
            valid_genes.append(gene)

    return valid_genes

def fetch_string_interactions(genes):

    url = "https://string-db.org/api/json/network"

    params = {
        "identifiers": "%0d".join(genes),
        "species": 9606,
        "required_score": 400
    }

    r = requests.get(url, params=params)
    return r.json()


def build_network(interactions):

    G = nx.Graph()

    for i in interactions:

        g1 = i["preferredName_A"]
        g2 = i["preferredName_B"]
        score = i["score"]

        G.add_edge(g1, g2, weight=score)

    return G


def visualize_network(G, output="results/gene_network.html"):

    net = Network(height="750px", width="100%", bgcolor="#111111", font_color="white")

    net.from_nx(G)

    net.write_html(output)

    print(f"[Network] Saved → {output}")

def add_disease_node(G, disease, genes):

    for gene in genes:

        G.add_node(disease, color="red", size=40)

        G.add_edge(disease, gene, weight=1)

    return G

def generate_gene_network(df, disease="Cancer", top_n=15):

    genes = df.head(top_n)["gene"].tolist()

    # temel filtre
    genes = [g for g in genes if g.isupper() and len(g) < 10]

    # NCBI doğrulaması
    genes = validate_genes_with_ncbi(genes)

    print("Validated genes:", genes)

    # STRING interaction çek
    interactions = fetch_string_interactions(genes)

    print("Interactions returned:", len(interactions))

    if not interactions:
        print("⚠ No interactions found — network will be sparse")

    G = build_network(interactions)

    # disease node ekle
    G = add_disease_node(G, disease, genes)

    visualize_network(G)