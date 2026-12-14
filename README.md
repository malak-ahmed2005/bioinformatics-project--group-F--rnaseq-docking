# group-F
 
## Overview
This study investigated transcriptional responses to a lipopeptide preparation derived from Bacillus velezensis HJ1 in Escherichia coli O157 NCCP 15739 and Listeria monocytogenes KCTC 13064. RNA sequencing was used to characterize treatment-associated changes in gene expression in the two species. ,followed by functional enrichment and molecular docking.

## Data
Accession	PRJNA1571004; GEO: GSE356756

Data Type:	Transcriptome or Gene expression

Scope:	Multispecies
- Organism: Escherichia coli O157 NCCP 15739
- Organism: Listeria monocytogenes KCTC 13064
- Experimental design:Bacterial suspensions were exposed to the HJ1-derived lipopeptide preparation at a species-specific subinhibitory concentration for 2 h. Untreated bacterial suspensions maintained under the same experimental conditions served as controls. Three independent biological replicates were prepared per group.Bacterial cultures were prepared as described in the manuscript; glycerol stocks were revived on tryptic soy agar and inocula were prepared in tryptic soy broth.Total RNA was extracted using RiboEx reagent (GeneAll Biotechnology, Republic of Korea) according to the manufacturer's instructions. RNA quantity and quality were assessed prior to library preparation. Ribosomal RNA was depleted using the NEBNext rRNA Depletion Kit (Bacteria; New England Biolabs, USA). Strand-specific libraries were prepared using the TruSeq Stranded Total RNA Library Prep Gold Kit (Illumina, USA) and sequenced on the Illumina NovaSeq X platform in paired-end mode (101 bp) by Macrogen (Republic of Korea).
  
- 12 samples were provided , 6 for each organism.Each organism had 3 HJ1-derived lipopeptide-treated biological replicates,and 3 untreated control biological replicates 


## Google Colab Notebooks
- FastQC,Trimming and mapping 

   E.coli:https://colab.research.google.com/drive/1H0angFKZGS-lqhWLz1WqqIz5eQekk7Iz?usp=sharing
   L.monocytogenes:https://colab.research.google.com/drive/1jKV9a_viDJrfEtA2Kg7VYuOhhYDaiQFL
- Count matrix preparation
  
   E.coli:https://colab.research.google.com/drive/1lsX0v7SlkdcwzLamQm-s-WDFQ2ucbNYR?usp=sharing
   L.monocytogenes:https://colab.research.google.com/drive/1rCa06jXNZzifViZlLQ2v67kcEcH5jJhY?usp=sharing
- Normalization & Differential Expression Analysis (DESeq2)  
 
  E.coli:https://colab.research.google.com/drive/1lsX0v7SlkdcwzLamQm-s-WDFQ2ucbNYR?usp=sharing
  L.monocytogenes:https://colab.research.google.com/drive/1jOELVFnalDbFsBeamxjWd6tzhHZrg7aP



- Functional Enrichment Analysis
  
  E.coli:https://drive.google.com/file/d/1yrrhsdIFdrSdzgJZdFQdJg5SJLFrgd94/view?usp=sharing
  L.monocytogenes:https://colab.research.google.com/drive/1mflvOsbrRaQ13lYyDeMAK8yM2WgR5Tma?usp=sharing

  ## Proteomics
  - gromacs:https://drive.google.com/drive/folders/19RwJkxlMdGVywnhBf_3Q5bxG_WHXLU7B?usp=drive_link
 
## Results
All generated figures and tables are included in this repository.

## Comparisons Summary

Differential expression analysis was performed independently
for each comparison. Key DEGs were selected based on adjusted
p-value (padj) and log2 fold change thresholds.


## Report
📄 
