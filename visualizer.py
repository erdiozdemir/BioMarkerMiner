"""
Step 6 – Visualizer
Generates interactive Plotly charts from the scored biomarker DataFrame
and saves them as HTML files in the results/ folder.
"""

import os
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
from plotly.subplots import make_subplots

_RESULTS_DIR = os.path.join(os.path.dirname(__file__), "results")


def _bar_chart(df: pd.DataFrame, top_n: int = 20) -> go.Figure:
    """Bar chart – Top-N biomarkers by composite score."""
    top = df.head(top_n).copy()
    top = top.sort_values("score")  # ascending so highest is at top of horizontal bar

    fig = px.bar(
        top,
        x="score",
        y="gene",
        orientation="h",
        color="score",
        color_continuous_scale="Teal",
        labels={"score": "Biomarker Score", "gene": "Gene / Entity"},
        title=f"Top {top_n} Candidate Biomarkers – Hepatocellular Carcinoma",
        text=top["score"].apply(lambda s: f"{s:.3f}"),
    )
    fig.update_traces(textposition="outside")
    fig.update_layout(
        plot_bgcolor="#0f172a",
        paper_bgcolor="#0f172a",
        font=dict(color="#e2e8f0", family="Inter, sans-serif", size=13),
        title_font_size=18,
        coloraxis_showscale=False,
        margin=dict(l=120, r=40, t=70, b=50),
        height=max(400, top_n * 28),
    )
    fig.update_xaxes(gridcolor="#1e293b", zerolinecolor="#334155")
    fig.update_yaxes(gridcolor="#1e293b")
    return fig


def _scatter_chart(df: pd.DataFrame) -> go.Figure:
    """Scatter plot – Literature frequency vs. ClinVar disease relevance."""
    fig = px.scatter(
        df,
        x="frequency",
        y="clinvar_count",
        size="score",
        color="score",
        color_continuous_scale="Plasma",
        hover_name="gene",
        hover_data={"score": ":.3f", "ncbi_gene_id": True, "uniprot_id": True},
        labels={
            "frequency":    "Literature Frequency",
            "clinvar_count": "ClinVar Variant Count",
            "score":        "Composite Score",
        },
        title="Biomarker Landscape – Frequency vs. Disease Relevance",
        text="gene",
    )
    fig.update_traces(textposition="top center", marker=dict(opacity=0.85, line=dict(width=0.5, color="#ffffff")))
    fig.update_layout(
        plot_bgcolor="#0f172a",
        paper_bgcolor="#0f172a",
        font=dict(color="#e2e8f0", family="Inter, sans-serif", size=12),
        title_font_size=18,
        coloraxis_showscale=True,
        margin=dict(l=60, r=40, t=70, b=60),
    )
    fig.update_xaxes(gridcolor="#1e293b", zerolinecolor="#334155")
    fig.update_yaxes(gridcolor="#1e293b", zerolinecolor="#334155")
    return fig


def _summary_table(df: pd.DataFrame, top_n: int = 15) -> go.Figure:
    """Interactive ranked table of top biomarkers."""
    top = df.head(top_n).reset_index()
    fig = go.Figure(data=[go.Table(
        columnwidth=[40, 130, 90, 110, 130, 130, 80],
        header=dict(
            values=["Rank", "Gene/Entity", "Frequency", "ClinVar Variants", "NCBI Gene ID", "UniProt ID", "Score"],
            fill_color="#1e40af",
            align="center",
            font=dict(color="white", size=12, family="Inter, sans-serif"),
            line_color="#1e293b",
        ),
        cells=dict(
            values=[
                top["rank"],
                top["gene"],
                top["frequency"],
                top["clinvar_count"],
                top["ncbi_gene_id"],
                top["uniprot_id"],
                top["score"].apply(lambda s: f"{s:.4f}"),
            ],
            fill_color=[["#0f172a", "#1e293b"] * (top_n // 2 + 1)],
            align="center",
            font=dict(color="#e2e8f0", size=11, family="Inter, sans-serif"),
            line_color="#334155",
        ),
    )])
    fig.update_layout(
        title="Ranked Biomarker Summary Table",
        paper_bgcolor="#0f172a",
        font=dict(color="#e2e8f0", family="Inter, sans-serif"),
        title_font_size=16,
        margin=dict(l=10, r=10, t=50, b=10),
    )
    return fig


def generate_visualizations(df: pd.DataFrame, top_n: int = 20, open_browser: bool = True):
    """
    Generate all charts and save them to results/.

    Args:
        df:           Scored biomarker DataFrame from scorer.score_biomarkers().
        top_n:        Number of top biomarkers to show in bar chart.
        open_browser: If True, open each chart in the default browser.
    """
    if df.empty:
        print("[Visualizer] Empty DataFrame – nothing to plot.")
        return

    os.makedirs(_RESULTS_DIR, exist_ok=True)
    charts = {
        "top_biomarkers.html":   _bar_chart(df, top_n),
        "biomarker_scatter.html": _scatter_chart(df),
        "biomarker_table.html":  _summary_table(df, min(top_n, len(df))),
    }

    for filename, fig in charts.items():
        path = os.path.join(_RESULTS_DIR, filename)
        fig.write_html(path, include_plotlyjs="cdn")
        print(f"[Visualizer] Saved → {path}")
        if open_browser:
            fig.show()


if __name__ == "__main__":
    import sys, os
    sys.path.insert(0, os.path.dirname(__file__))
    from scorer import score_biomarkers

    sample_records = [
        {"gene": "TP53",   "frequency": 42, "clinvar_count": 3200, "ncbi_gene_id": "7157", "uniprot_id": "P04637"},
        {"gene": "AFP",    "frequency": 38, "clinvar_count": 45,   "ncbi_gene_id": "174",  "uniprot_id": "P02771"},
        {"gene": "VEGFA",  "frequency": 31, "clinvar_count": 120,  "ncbi_gene_id": "7422", "uniprot_id": "P15692"},
        {"gene": "MYC",    "frequency": 25, "clinvar_count": 980,  "ncbi_gene_id": "4609", "uniprot_id": "P01106"},
        {"gene": "CTNNB1", "frequency": 19, "clinvar_count": 610,  "ncbi_gene_id": "1499", "uniprot_id": "P35222"},
        {"gene": "PTEN",   "frequency": 17, "clinvar_count": 2800, "ncbi_gene_id": "5728", "uniprot_id": "P60484"},
        {"gene": "AXIN1",  "frequency": 14, "clinvar_count": 90,   "ncbi_gene_id": "8312", "uniprot_id": "O15169"},
        {"gene": "CDH1",   "frequency": 12, "clinvar_count": 1500, "ncbi_gene_id": "999",  "uniprot_id": "P12830"},
    ]
    df = score_biomarkers(sample_records)
    generate_visualizations(df, top_n=8)
