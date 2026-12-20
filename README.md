# DRMutaScan

**Version 1.2.1**

DRMutaScan is a bioinformatics software for detecting drug resistance gene mutations directly from assembled pathogen genome FASTA files. It identifies SNPs, short indels, and large deletions (>50 bp), and automatically reports codon and amino acid changes. The tool is designed to work with assembled genomes (no raw reads required), making it ideal for mining the vast amount of publicly available assembled genome data.
Features
    Direct input: works with assembled genome FASTA files – no raw sequencing reads needed.
    Batch processing: analyze multiple samples and multiple resistance genes simultaneously.
    SNP detection: outputs DNA mutation, codon change, and amino acid change.
    Short indel detection: provides flanking sequences (10 bp upstream + 20 bp downstream) to help identify false positives caused by third‑generation sequencing in short tandem repeat regions.
    Large deletion detection: detects deletions >50 bp and reports the exact deleted sequence.
    Comprehensive output: generates a sample × gene mutation matrix (CSV) for downstream statistical analysis.

Installation
Conda installation (recommended)
DRMutaScan is available from the Bioconda channel. First, add the required channels:
conda config --add channels defaults
conda config --add channels bioconda
conda config --add channels conda-forge
conda config --set channel_priority flexible

Then install the package:
conda create -n drmutascan drmutascan
conda activate drmutascan

Docker installation
    Build from source:
    git clone https://github.com/luhan125/Drmutascan.git
    cd Drmutascan
    docker build -t drmutascan:1.2.1 .
    Run:
    docker run --rm -v /path/genomes:/data/genomes -v /path/genes:/data/genes -v /path/out:/data/out \
        drmutascan:1.2.1 /data/genomes /data/genes /data/out

Source installation (advanced)
    Clone the repository:
    git clone https://github.com/luhan125/Drmutascan.git
    cd Drmutascan
    Install required dependencies:
        BLAST
        SAMtools >=1.13
        BEDTools
        LAST
        OpenJDK
        Python 3.8+ with packages: biopython, pandas, numpy
    Add the scripts/ directory to your PATH and set the DRMUTASCAN_HOME environment variable:
    export PATH="/path/to/Drmutascan/scripts:$PATH"
    export DRMUTASCAN_HOME="/path/to/Drmutascan"
    Ensure all .sh scripts are executable:
    chmod +x scripts/*

Usage
DRMutaScan <GENOME_DIR> <GENE_DIR> <OUT_DIR>
    GENOME_DIR: directory containing assembled genome FASTA files (each file corresponds to one sample; the base name without extension is used as sample ID)
    GENE_DIR: directory containing reference resistance gene FASTA files (one file per gene)
    OUT_DIR: output directory where all results will be stored

Example:
DRMutaScan /path/to/genomes /path/to/genes /path/to/output

Help
DRMutaScan -h

Displays detailed help information, including dependencies and output format.
Output Structure
OUT_DIR/
├── results/
│   └── mutation_results.csv          # main sample × gene mutation matrix
├── IDoc/                              # consolidated intermediate files
├── {gene1}/                           # per‑gene subdirectory
│   └── results/                       # detailed analysis files for each gene
├── {gene2}/                           # ...
└── sample_infor.txt                   # list of sample names

Main output: mutation_results.csv
A CSV file where rows represent samples and columns represent reference genes (and some flanking regions). Each cell contains mutation information formatted as:
SNP( DNA|codon|AA, DNA|codon|AA, ... )ShortInsert(STR:...|infor:...)ShortDel(STR:...|infor:...)Long_Insert(...)Long_del(...)
    SNP: DNA mutation, codon change, and amino acid change separated by |. Multiple mutations are comma‑separated.
    ShortInsert/ShortDel: STR shows the flanking sequence (10bp upstream + 20bp downstream) for manual inspection; infor shows the mutation
    Long_Insert/Long_del: the actual sequence of large insertions or deletions (>50bp). Empty parentheses mean no such mutation.

Example cell:
SNP(G52T|GTC18TTC|V18F, C228T|TGC76TGT|)ShortInsert(STR:|infor:)ShortDel(STR:|infor:)Long_Insert()Long_del()

Requirements
    Linux operating system
    BLAST+ (2.9+)
    SAMtools (1.13 or higher)
    BEDTools (2.29+)
    LAST (1.0+)
    OpenJDK (11+)
    Python 3.8+ with biopython, pandas, numpy

The Conda installation automatically resolves all dependencies.

MIT License
Contact & Support

    Issue tracker: https://github.com/luhan125/Drmutascan/issues

    Email: luhan8521@126.com

Acknowledgments
DRMutaScan uses several open‑source tools: BLAST+, SAMtools, BEDTools, LAST, Picard, and Biopython. We thank the developers of these excellent packages.