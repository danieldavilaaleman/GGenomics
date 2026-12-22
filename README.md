# Microbiome analysis for geomicrobiology
This repository contains the scripts used for a comprehensive analysis of metagenomic data for geomicrobiology samples.

## Pipeline
1. Quality control `fastp`
2. Checking QC output `MultiQC`
3. Taxonomic classification and generation of OTU table `singleM`
4. Protein-level assembly `plass`
5. Functional annotation `eggnog-mapper`
6. Biodegradation capacity `CANT-HYD`
7. Biosurfactants production `HADEG`
8. Anaerobic/aerobic microbiome? `oxymetaG`
