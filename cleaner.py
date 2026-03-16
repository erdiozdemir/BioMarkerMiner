"""
Step 2 – Text Cleaner
Removes noise from raw biomedical abstracts before NLP processing.
"""

import re
import unicodedata


# Common English stopwords (small set – avoids NLTK dependency)
_STOPWORDS = {
    "a", "an", "the", "and", "or", "but", "in", "on", "at", "to", "for",
    "of", "with", "by", "from", "is", "was", "are", "were", "be", "been",
    "being", "have", "has", "had", "do", "does", "did", "will", "would",
    "could", "should", "may", "might", "shall", "can", "this", "that",
    "these", "those", "it", "its", "we", "our", "they", "their", "there",
    "as", "also", "such", "which", "who", "whom", "not", "no", "nor",
}


def clean_text(text: str) -> str:
    """
    Clean a single abstract string:
    1. Normalise unicode to ASCII-compatible form.
    2. Strip HTML/XML tags.
    3. Remove special characters (keep letters, digits, spaces, hyphens).
    4. Collapse multiple whitespace into single space.
    5. Strip leading/trailing whitespace.

    Intentionally does NOT lowercase – gene names are case-sensitive
    (e.g., TP53 ≠ tp53). Lowercase conversion is handled inside the
    NER extractor where needed.
    """
    # Unicode normalisation
    text = unicodedata.normalize("NFKD", text)
    # Remove HTML/XML tags
    text = re.sub(r"<[^>]+>", " ", text)
    # Remove non-printable control characters
    text = re.sub(r"[\x00-\x1f\x7f-\x9f]", " ", text)
    # Keep only letters, digits, spaces, hyphens, parentheses (common in gene names)
    text = re.sub(r"[^A-Za-z0-9\s\-()]", " ", text)
    # Collapse whitespace
    text = re.sub(r"\s+", " ", text).strip()
    return text


def clean_corpus(abstracts: list[str]) -> list[str]:
    """
    Clean a list of abstract strings and return the cleaned list
    (empty strings after cleaning are dropped).
    """
    cleaned = [clean_text(ab) for ab in abstracts]
    cleaned = [c for c in cleaned if len(c) > 20]
    print(f"[Cleaner] Cleaned {len(cleaned)} abstracts (discarded empties).")
    return cleaned


if __name__ == "__main__":
    sample = [
        "<p>BRCA1 and TP53 are <b>tumor suppressor</b> genes implicated in breast & liver cancer.</p>",
        "IL-6, TNF-α and NF-κB signalling pathways play a role in HCC progression.",
    ]
    for orig, clean in zip(sample, clean_corpus(sample)):
        print(f"ORIGINAL : {orig}")
        print(f"CLEANED  : {clean}\n")
