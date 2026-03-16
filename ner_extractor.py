"""
Step 3 – Gene / Protein NER Extractor
Uses scispaCy (en_ner_bc5cdr_md) to identify chemical and disease entities.
Also uses a custom gene-symbol regex as a lightweight fallback.
"""

import re
import warnings
from collections import Counter

# Suppress harmless spaCy FutureWarning about set union in tokenizer
warnings.filterwarnings("ignore", category=FutureWarning, module="spacy")
from typing import Optional

try:
    import spacy
    _SPACY_AVAILABLE = True
except ImportError:
    _SPACY_AVAILABLE = False

# Regex pattern for common human gene symbols: 2-8 uppercase letters optionally
# followed by digits (e.g. TP53, BRCA1, AFP, VEGFA, MYC, CDK2).
_GENE_REGEX = re.compile(r"\b([A-Z][A-Z0-9]{1,7})\b")

# Known false-positive uppercased words to filter out
# Includes: common English words, boolean operators, medical/statistical abbreviations,
# study design terms, and database/tool names.
_BLACKLIST = {
    # Boolean / logical operators (cause broken DB queries)
    "AND", "OR", "NOT", "BUT", "FOR", "NOR",
    # Common English words that happen to be all-caps
    "THE", "WITH", "FROM", "THIS", "THAT", "WERE", "HAVE", "BEEN",
    "THAN", "WHEN", "ALSO", "INTO", "SUCH", "BOTH", "EACH", "THEIR",
    "THESE", "THOSE", "WHILE", "AFTER", "UNDER", "USING", "AMONG",
    # Medical / statistical abbreviations
    "DNA", "RNA", "MRNA", "PCR", "ELISA", "CT", "MRI", "CI",
    "HR", "BMI", "OS", "PFS", "DFS", "RFS", "AUC", "ROC",
    "SD", "SE", "SEM", "IQR", "RR", "OR", "OR",
    # Clinical / epidemiological
    "HCC", "HBV", "HCV", "AFP", "PIVKA", "ALT", "AST", "GGT",
    "CRP", "IL", "TNF", "IFN", "TGF", "LDH",
    # Organisations / databases / tools
    "WHO", "FDA", "NCI", "NIH", "NCBI", "USA", "UK", "EU",
    "TCGA", "GEO", "KEGG", "GO", "GSEA", "FISH", "IHC", "GWAS",
    # Units / generic terms
    "IC", "EC", "NA", "ND", "NS", "vs", "VS",
}

_MODEL_NAME = "en_ner_bc5cdr_md"
_nlp: Optional[object] = None  # lazy-loaded


def _load_model():
    """Load scispaCy model lazily (once per process)."""
    global _nlp
    if _nlp is None:
        if not _SPACY_AVAILABLE:
            raise ImportError("spaCy is not installed. Run: pip install spacy scispacy")
        try:
            _nlp = spacy.load(_MODEL_NAME)
            print(f"[NER] Loaded scispaCy model: {_MODEL_NAME}")
        except OSError:
            print(
                f"[NER] WARNING: Model '{_MODEL_NAME}' not found. "
                "Falling back to regex-only extraction.\n"
                "Install with:\n"
                "  pip install https://s3-us-west-2.amazonaws.com/ai2-s2-scispacy/"
                "releases/v0.5.4/en_ner_bc5cdr_md-0.5.4.tar.gz"
            )
            _nlp = None
    return _nlp


def extract_genes(abstracts: list[str]) -> Counter:
    """
    Extract gene/protein/chemical entity names from a list of abstract texts.

    Strategy:
    1. If scispaCy model is available → use NER (CHEMICAL + DISEASE entities).
    2. Additionally apply a gene-symbol regex over every abstract.
    3. Merge both sources into a single frequency Counter.

    Args:
        abstracts: List of cleaned abstract strings.

    Returns:
        Counter mapping entity name → mention count, sorted descending.
    """
    nlp = _load_model()
    entity_counts: Counter = Counter()

    for text in abstracts:
        # --- scispaCy NER ---
        if nlp is not None:
            doc = nlp(text)
            for ent in doc.ents:
                if ent.label_ in ("CHEMICAL", "DISEASE"):
                    name = ent.text.strip()
                    if len(name) > 1:
                        entity_counts[name] += 1

        # --- Regex gene-symbol fallback / supplement ---
        for match in _GENE_REGEX.finditer(text):
            symbol = match.group(1)
            if symbol not in _BLACKLIST and len(symbol) >= 2:
                entity_counts[symbol] += 1

    # Return as a sorted Counter (most common first)
    sorted_counts = Counter(dict(entity_counts.most_common()))
    print(f"[NER] Unique entities extracted: {len(sorted_counts)}")
    return sorted_counts


if __name__ == "__main__":
    sample_abstracts = [
        "BRCA1 and TP53 mutations are frequently observed in hepatocellular carcinoma. "
        "AFP levels serve as a serum biomarker for HCC detection. "
        "Sorafenib targets VEGFA and inhibits tumour angiogenesis.",
        "EpCAM expression in hepatocellular carcinoma correlates with poor prognosis. "
        "Cisplatin and doxorubicin resistance is mediated by MDR1 overexpression.",
    ]
    counts = extract_genes(sample_abstracts)
    print("\nTop entities:")
    for name, freq in counts.most_common(10):
        print(f"  {name}: {freq}")
