"""
BioMarker Miner – Main Pipeline Orchestrator
=============================================
Runs the full 6-step biomarker discovery pipeline:

  1. Fetch PubMed abstracts
  2. Clean text
  3. Extract gene/protein entities (NER)
  4. Match against NCBI Gene / UniProt / ClinVar
  5. Score and rank biomarkers
  6. Generate visualizations

Usage (from project root):
    python main.py
    python main.py --query "hepatocellular carcinoma" --max_results 50 --top_n 20
"""

import argparse
import sys
import os
import time
import matplotlib.pyplot as plt
import seaborn as sns
# ── Pipeline modules ──────────────────────────────────────────────────────────
from fetcher       import fetch_articles
from cleaner       import clean_corpus
from ner_extractor import extract_genes
from db_matcher    import match_entities
from scorer        import score_biomarkers
from visualizer    import generate_visualizations
from network_builder import generate_gene_network
from pathway_enrichment import run_pathway_enrichment

# ─────────────────────────────────────────────────────────────────────────────
# Banner
# ─────────────────────────────────────────────────────────────────────────────
BANNER = r"""
╔══════════════════════════════════════════════════════╗
║          B I O M A R K E R   M I N E R               ║
║   PubMed → NLP → DB Match → Score → Visualize        ║
╚══════════════════════════════════════════════════════╝
"""


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="BioMarker Miner – automated biomarker discovery pipeline",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    parser.add_argument(
        "--query",
        type=str,
        default="hepatocellular carcinoma",
        help="PubMed search query (disease, gene, keyword, etc.)",
    )
    parser.add_argument(
        "--max_results",
        type=int,
        default=50,
        help="Maximum number of PubMed abstracts to retrieve",
    )
    parser.add_argument(
        "--top_n",
        type=int,
        default=20,
        help="Number of top biomarkers to visualise",
    )
    parser.add_argument(
        "--db_top",
        type=int,
        default=30,
        help="Number of top entities to query against biological databases",
    )
    parser.add_argument(
        "--no_browser",
        action="store_true",
        help="Save charts to results/ but do not open them in the browser",
    )
    return parser.parse_args()


# ─────────────────────────────────────────────────────────────────────────────
# Pipeline
# ─────────────────────────────────────────────────────────────────────────────

def run_pipeline(
    query: str,
    max_results: int = 50,
    top_n: int = 20,
    db_top: int = 30,
    open_browser: bool = True,
):
    """Execute the full BioMarker Miner pipeline end-to-end."""

    start = time.time()
    print(BANNER)

    # ── Step 1: Fetch ─────────────────────────────────────────────────────────
    print("=" * 56)
    print("  STEP 1 / 6 – Fetching PubMed abstracts …")
    print("=" * 56)
    abstracts = fetch_articles(query, max_results=max_results)
    if not abstracts:
        print("[Pipeline] No abstracts retrieved. Exiting.")
        sys.exit(1)

    # ── Step 2: Clean ─────────────────────────────────────────────────────────
    print("\n" + "=" * 56)
    print("  STEP 2 / 6 – Cleaning text …")
    print("=" * 56)
    cleaned = clean_corpus(abstracts)

    # ── Step 3: NER ───────────────────────────────────────────────────────────
    print("\n" + "=" * 56)
    print("  STEP 3 / 6 – Extracting gene / protein entities …")
    print("=" * 56)
    entity_counts = extract_genes(cleaned)
    if not entity_counts:
        print("[Pipeline] No entities found. Try a broader query.")
        sys.exit(1)

    print("\n  Top 10 raw entities (before DB matching):")
    for name, cnt in entity_counts.most_common(10):
        print(f"    {name:20s}  mentions: {cnt}")

    # ── Step 4: DB Match ──────────────────────────────────────────────────────
    print("\n" + "=" * 56)
    print("  STEP 4 / 6 – Matching against biological databases …")
    print("=" * 56)
    db_records = match_entities(entity_counts, top_n=db_top)

    # ── Step 5: Score ─────────────────────────────────────────────────────────
    print("\n" + "=" * 56)
    print("  STEP 5 / 6 – Scoring biomarkers …")
    print("=" * 56)
    df = score_biomarkers(db_records)
    if df.empty:
        print("[Pipeline] Scoring produced no results.")
        sys.exit(1)

    # Print top results to console
    print(f"\n  Top {min(top_n, len(df))} Biomarker Candidates:")
    print(df.head(top_n).to_string())

    # ── Step 6: Visualize ─────────────────────────────────────────────────────
    print("\n" + "=" * 56)
    print("  STEP 6 / 6 – Generating visualizations …")
    print("=" * 56)
    generate_visualizations(df, top_n=top_n, open_browser=open_browser)

    # ── Step 7: Gene Network ─────────────────────────────────────────────
    print("\n" + "=" * 56)
    print("  STEP 7 / 7 – Building gene interaction network …")
    print("=" * 56)

    generate_gene_network(df, disease=query, top_n=top_n)

    # ── Step 8: Pathway Enrichment Analysis ─────────────────────────────────────────────

    # Step 8 – Pathway enrichment
    print("\n" + "=" * 56)
    print("  STEP 8 / 8 – Pathway enrichment analysis …")
    print("=" * 56)

    genes = df.head(top_n)["gene"].tolist()
    genes = [g for g in genes if g.isupper() and len(g) < 10]

    # enrichment çalıştır, df döndürsün
    pathway_df = run_pathway_enrichment(genes)  # bu fonksiyon bir DataFrame döndürmeli

    # ── Bar chart fonksiyonu ──
    def plot_pathway_bar(df, top_n=10, output="results/pathway_bar.png"):
        df_plot = df.sort_values("combined_score", ascending=False).head(top_n)
        plt.figure(figsize=(10, 6))
        sns.barplot(
            x="combined_score",
            y="pathway",
            data=df_plot,
            hue="pathway",
            palette="viridis",
            dodge=False,
            legend=False
        )
        plt.xlabel("Combined Score")
        plt.ylabel("Pathway")
        plt.title("Top Enriched Pathways")
        plt.tight_layout()
        plt.savefig(output, dpi=300)
        plt.show()
        print(f"[Pathway Plot] Saved → {output}")

    # ── Bar chart çiz ──
    plot_pathway_bar(pathway_df, top_n=10)

    elapsed = time.time() - start
    print(f"\n✅  Pipeline complete in {elapsed:.1f}s")
    print(f"   Results saved to: {os.path.join(os.path.dirname(__file__), 'results')}")

# ─────────────────────────────────────────────────────────────────────────────
# Entry point
# ─────────────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    args = parse_args()

    user_query = input(f"Enter disease or keyword to analyze (default: {args.query}): ")

    if user_query.strip() != "":
        args.query = user_query

    run_pipeline(
        query=args.query,
        max_results=args.max_results,
        top_n=args.top_n,
        db_top=args.db_top,
        open_browser=not args.no_browser,
    )
