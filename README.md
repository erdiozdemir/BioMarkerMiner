# BioMarkerMiner

BioMarkerMiner is a Python-based bioinformatics pipeline designed to automatically discover potential biomarker genes from biomedical literature.

The pipeline mines PubMed articles, extracts gene names from scientific text, ranks potential biomarkers, and visualizes gene interactions and enriched biological pathways.

This project demonstrates how computational tools can assist in identifying candidate biomarkers for diseases using publicly available biomedical databases.

---

# Project Overview

Identifying disease biomarkers from large volumes of biomedical literature can be challenging and time-consuming.

BioMarkerMiner automates this process by integrating literature mining, gene extraction, network analysis, and pathway enrichment.

The pipeline performs the following steps:

1. PubMed literature mining  
2. Gene extraction from biomedical text  
3. Biomarker scoring and ranking  
4. Gene validation using NCBI resources  
5. Gene interaction network construction using STRING database  
6. Pathway enrichment analysis  
7. Visualization of gene networks and enriched pathways

---

# Pipeline Workflow

User Input → Disease Keyword

↓  

PubMed Literature Mining

↓  

Gene Extraction (NLP)

↓  

Biomarker Scoring

↓  

Gene Validation (NCBI)

↓  

Gene Interaction Network (STRING)

↓  

Pathway Enrichment Analysis

↓  

Visualization

---

# Example Output

## Gene Interaction Network

Interactive network showing relationships between biomarker genes.

## Pathway Enrichment Analysis

Bar chart visualization of significantly enriched biological pathways.

---

# Technologies Used

Python  
PubMed API  
STRING Database  
Enrichr  
NetworkX  
PyVis  
Pandas  
Matplotlib  
Seaborn  

---

# Example Usage

<img wi<img width="1412" height="1080" alt="8" src="https://github.com/user-attachments/assets/4ba72471-31e3-439f-b2be-48c3917be8a6" />
<img width="1482" height="1080" alt="1" src="https://github.com/user-attachments/assets/73cc6eda-6f54-421b-8f99-4342bf2ff8b4" />
<img width="1482" height="1080" alt="2" src="https://github.com/user-attachments/assets/8fe7bff3-fbf1-4295-8d22-16ab7fa89ec6" />
<img width="1481" height="1080" alt="3" src="https://github.com/user-attachments/assets/6d11411f-10b3-40b2-991b-10dca92022e0" />
<img width="1487" height="885" alt="4" src="https://github.com/user-attachments/assets/cb55b6dc-78cd-4090-9aae-b3c10a53d349" />
<img width="1471" height="1026" alt="5" src="https://github.com/user-attachments/assets/f4972b32-c2dd-47ae-a1c0-8d3016cdb8a2" />
<img width="1473" height="1080" alt="6" src="https://github.com/user-attachments/assets/0c021056-2f27-4a4b-9d2c-b1927a1c3667" />
<img width="1467" height="1080" alt="7" src="https://github.com/user-attachments/assets/84a4094c-009f-4a99-8b5a-81cedbce5e9a" />
dth="1412" height="1080" alt="8" src="https://github.com/user-attachments/assets/f1a33abc-1b66-4520-91b7-5e813164dbbe" />

The pipeline will automatically:

• Mine relevant PubMed articles  
• Extract candidate biomarker genes  
• Build gene interaction networks  
• Perform pathway enrichment analysis  
• Generate visualizations

---

# Future Improvements

• Web-based interface for user interaction  
• Integration with additional biomedical databases  
• Improved gene name recognition using NLP models  
• Interactive visualization dashboard

---

# Author

Erdi Özdemir  
Molecular Biology and Genetics Graduate  
Interested in Bioinformatics and Computational Biology


Run the pipeline with a disease keyword:
