# Pathway-Informed Graph Neural Network for Alzheimer's Disease Classification

A graph neural network that classifies Alzheimer's disease from gene expression and DNA methylation. Genes are nodes, STRING protein–protein interactions are edges, and genes are pooled into pathways.
![Model](Model.png)

## Installation

    git clone https://github.com/emanalhamdi90/Pathway-Informed-Graph-Neural-Network-for-Alzheimer-s-Disease-Classification-.git
    cd Pathway-Informed-Graph-Neural-Network-for-Alzheimer-s-Disease-Classification-
    pip install -r requirements.txt


## Data

Download the files and place them in `data/`:

| Data | Download |
|---|---|
| Gene expression (GSE132903) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE132903 |
| DNA methylation (GSE134379, middle temporal gyrus samples) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE134379 |
| CpG annotation, Illumina 450K (GPL13534) | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL13534 |
| STRING v12.0 links | https://stringdb-downloads.org/download/protein.links.v12.0/9606.protein.links.v12.0.txt.gz |
| STRING v12.0 protein info | https://stringdb-downloads.org/download/protein.info.v12.0/9606.protein.info.v12.0.txt.gz |
| Reactome pathways | https://reactome.org/download/current/ReactomePathways.gmt.zip |
| KEGG pathways (Enrichr) | https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=KEGG_2021_Human |
| WikiPathways (Enrichr) | https://maayanlab.cloud/Enrichr/geneSetLibrary?mode=text&libraryName=WikiPathways_2024_Human |

## Usage

Check the input data:

    python scripts/check_data.py --data_dir data

The model code will be added .
