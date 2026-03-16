"""
Step 5 – Biomarker Scorer
Calculates a composite score for each candidate biomarker and produces a
ranked DataFrame saved to results/biomarkers.csv.

Score formula (both components normalised to [0, 1]):
    score = 0.5 * norm_frequency + 0.5 * norm_disease_relevance
"""

import os
import pandas as pd


_RESULTS_DIR = os.path.join(os.path.dirname(__file__), "results")


def _normalise(series: pd.Series) -> pd.Series:
    """Min-max normalise a pandas Series to [0, 1]. Returns zeros if flat."""
    mn, mx = series.min(), series.max()
    if mx == mn:
        return pd.Series([0.0] * len(series), index=series.index)
    return (series - mn) / (mx - mn)


def score_biomarkers(db_records: list[dict]) -> pd.DataFrame:
    """
    Compute a biomarker score for each record returned by db_matcher.

    Args:
        db_records: List of dicts from db_matcher.match_entities().

    Returns:
        Sorted DataFrame with columns:
          rank, gene, frequency, clinvar_count, ncbi_gene_id, uniprot_id, score
    """
    if not db_records:
        print("[Scorer] No records to score.")
        return pd.DataFrame()

    df = pd.DataFrame(db_records)

    # Normalise the two scoring dimensions
    df["norm_freq"]      = _normalise(df["frequency"].astype(float))
    df["norm_clinvar"]   = _normalise(df["clinvar_count"].astype(float))

    # Composite score
    df["score"] = (0.5 * df["norm_freq"] + 0.5 * df["norm_clinvar"]).round(4)

    # Sort descending by score
    df = df.sort_values("score", ascending=False).reset_index(drop=True)
    df.index += 1           # 1-based rank
    df.index.name = "rank"

    # Select and reorder output columns
    out_cols = ["gene", "frequency", "clinvar_count", "ncbi_gene_id", "uniprot_id", "score"]
    df = df[[c for c in out_cols if c in df.columns]]

    # Save to CSV
    os.makedirs(_RESULTS_DIR, exist_ok=True)
    csv_path = os.path.join(_RESULTS_DIR, "biomarkers.csv")
    df.to_csv(csv_path)
    print(f"[Scorer] Results saved → {csv_path}")

    return df


if __name__ == "__main__":
    sample_records = [
        {"gene": "TP53",  "frequency": 15, "clinvar_count": 3200, "ncbi_gene_id": "7157",  "uniprot_id": "P04637"},
        {"gene": "BRCA1", "frequency": 12, "clinvar_count": 5100, "ncbi_gene_id": "672",   "uniprot_id": "P38398"},
        {"gene": "AFP",   "frequency": 8,  "clinvar_count": 45,   "ncbi_gene_id": "174",   "uniprot_id": "P02771"},
        {"gene": "VEGFA", "frequency": 6,  "clinvar_count": 120,  "ncbi_gene_id": "7422",  "uniprot_id": "P15692"},
        {"gene": "MYC",   "frequency": 5,  "clinvar_count": 980,  "ncbi_gene_id": "4609",  "uniprot_id": "P01106"},
    ]
    df = score_biomarkers(sample_records)
    print(df.to_string())
