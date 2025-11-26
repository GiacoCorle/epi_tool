# Epigenrs (Temporary Name)

## Overview
`epigenrs` is a bioinformatics tool composed of three subprograms:

- **align** – Aligns sequencing data and performs peak calling.
- **infer** – Processes peak data to generate a ranked matrix.
- **plot** *(under construction)* – Visualizes results with RI/SI plots.

## Subprograms

### 1. `align`
#### Description
`align` processes raw FASTQ data, aligns reads using Bowtie2, and performs peak calling with MACS2. The workflow includes:
- Alignment with Bowtie2 using a specified index.
- Sorting and deduplication of BAM files with Picard.
- Peak calling with MACS2.
- Filtering peaks using a provided blacklist file.
- Generating an intermediate samplesheet for use in `infer`.

#### Output
An intermediate samplesheet containing:
- Sample ID
- Path to the aligned, sorted, and deduplicated BAM file
- Path to the cleaned narrowPeaks file

#### Requirements
- FASTQ samplesheet
- Bowtie2 index directory and prefix
- Chromosome sizes file
- Blacklist file

---

### 2. `infer`
#### Description
`infer` processes BAM and peak data, ranking peak intensities at each genomic position. If no custom BED file is provided, it generates a **genomic masterlist** of unique peak locations. This masterlist (or user-provided BED) is then used to aggregate peak rankings across samples and to calculate its sharing index (SI).

#### Output
A final matrix file suitable for downstream analysis or input for `plot`.

#### Requirements
- BAM-peaks samplesheet
- *(Optional)* Custom BED file

---

### 3. `plot`
#### Description
Generates RI/SI plots from the final matrix file. *(Feature under development.)*

#### Requirements
- Final matrix file

---

## Installation

### Option 1: Binary + Conda
A precompiled binary is available, but dependencies must be installed separately. Users can install dependencies manually or use Conda.

#### Conda Installation
A Conda environment file (`full_environment.yml`) is provided to ensure compatibility. Create the environment with:
```bash
conda env create --name [YOUR_ENVIRONMENT_NAME] -f full_environment.yml
```

### Option 2: Docker/Podman
Using a container eliminates the need for manual binary and dependency installation.

#### Building the Container
Run the following command in the directory containing the `Dockerfile`:
```bash
podman build -t epigen .
```

---

## Notes
- The `plot` subprogram is currently under development.
- Ensure that all required dependencies are installed for smooth execution.

For further details, please refer to the official documentation or open an issue if you encounter any problems.
# epi_tool
