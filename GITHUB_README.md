# VCF ACMG Variant Classification Pipeline

A bioinformatics pipeline for annotating genetic variants with ANNOVAR or VEP, filtering for pathogenic variants based on ACMG (American College of Medical Genetics and Genomics) criteria, generating clinical interpretations, and predicting disease inheritance from parental genomes.

## Features

- **Multi-format input**: Accept VCF files directly or convert FASTA sequences to VCF
- **Robust genome handling**: Works with all genome types (nuclear, mitochondrial, chloroplast, sex chromosomes)
- **Auto-detection**: Automatically detects genome type and configures processing accordingly
- **Variant annotation**: Support for both ANNOVAR and VEP annotation tools
- **ACMG filtering**: Filter variants by CADD score, gnomAD allele frequency, and ClinVar significance
- **Clinical interpretation**: Detailed clinical annotations including gene function, associated diseases, drug response recommendations, and ACMG criteria explanations
- **Pedigree analysis**: Predict child genome from two parental genomes and calculate disease inheritance probabilities
- **HTML reports**: Generate comprehensive HTML reports with all clinical details

## Supported Genome Types

| Genome Type | Examples | Circular | Auto-Detection |
|------------|----------|----------|----------------|
| Nuclear DNA | chr1-chr22, X, Y | No | By length (1-250Mb) |
| Mitochondrion | MT, NC_012920.1, chrM | Yes | By name/length (~16.5kb) |
| Chloroplast | Plastid sequences | Yes | By name |
| Sex chromosomes | chrX, chrY | No | By chromosome name |

## Pipeline Overview

```
[FASTA] ──┬──> FASTA to VCF ──┐
          │  (auto-detect)    │
[VCF] ────┴────────────────────┼──> Annotation ───> ACMG Filter ──> Clinical Interpretation ──> HTML Report
                                │                    │                │
                                │                    │                └──> pathogenic_variants_clinical.csv
                                │                    └──> pathogenic_variants.csv
                                └──> results/

[PARENT1] + [PARENT2] ──> Predict Child Genome ──> Child VCF ──> Annotation ──> Disease Risk Report
```

## ACMG Criteria Implemented

| Criteria | Description |
|----------|-------------|
| PVS1 | Null variant in gene where LOF is known mechanism |
| PS1 | Same amino acid change as established pathogenic variant |
| PS2 | De novo (confirmed parentage) |
| PS3 | Functional studies show damaging effect |
| PM1 | Located in mutational hot spot or functional domain |
| PM2 | Absent from population databases (gnomAD max AF < 0.001) |
| PM4 | Protein length changes due to in-frame indels or stop loss |
| PP1 | Cosegregation with disease in multiple affected family members |
| PP3 | Multiple lines of computational evidence support damaging effect |
| BA1 | MAF > 5% in population databases |

## Clinical Interpretation Database

The pipeline includes a curated database of clinically relevant genes including:

- **Oncogenes**: TP53, BRCA1, BRCA2, EGFR, APC
- **DNA repair genes**: MLH1, MSH2
- **Metabolic genes**: LDLR, SMPD1
- **Coagulation genes**: F8

Each gene entry includes:
- Biological function
- Associated diseases and inheritance patterns
- Drug response recommendations
- Clinical significance interpretation

## Pedigree Analysis

The pipeline can predict a child's genome from two parental genomes and calculate:

- **Child genome prediction** with recombination modeling
- **Variant inheritance** from each parent
- **Disease risk probability** based on inheritance mode:
  - Autosomal dominant
  - Autosomal recessive
  - X-linked recessive

### Disease Risk Database

| Gene | Disease | Inheritance |
|------|---------|-------------|
| TP53 | Li-Fraumeni syndrome | Autosomal dominant |
| BRCA1 | Hereditary breast/ovarian cancer | Autosomal dominant |
| BRCA2 | Hereditary breast cancer | Autosomal dominant |
| MLH1 | Lynch syndrome | Autosomal dominant |
| APC | Familial adenomatous polyposis | Autosomal dominant |
| LDLR | Familial hypercholesterolemia | Autosomal dominant |
| F8 | Hemophilia A | X-linked recessive |

## Usage

### Nextflow

```bash
# From VCF
nextflow run main.nf --input_vcf input.vcf --annot_tool annovar

# From FASTA (auto-detect genome type)
nextflow run main.nf --input_fasta input.fasta --reference reference.fa

# Specify genome type explicitly
nextflow run main.nf --input_fasta mitochondria.fasta --genome-type mitochondrion

# Pedigree analysis (predict child from parents)
nextflow run main.nf --input_pedigree parent1.fasta,parent2.fasta --reference reference.fa
```

### Command Line (Python scripts)

```bash
# FASTA to VCF with auto-detection
python scripts/fasta_to_vcf.py query.fasta reference.fa -o output.vcf

# Explicit genome type
python scripts/fasta_to_vcf.py query.fasta reference.fa -o output.vcf --genome-type mitochondrion

# Filter and annotate
python scripts/filter_acmg.py annotated.csv output.csv --cadd-min 25
python scripts/clinical_interpretation.py filtered.csv clinical.csv
```

## Output Files

| File | Description |
|------|-------------|
| `pathogenic_variants.csv` | Filtered variants meeting ACMG criteria |
| `pathogenic_variants_clinical.csv` | Same variants with full clinical interpretation |
| `acmg_report.html` | Interactive HTML report with all clinical details |
| `child_genome.fasta` | Predicted child genome (pedigree mode) |
| `disease_risk_report.json` | Disease inheritance probabilities (pedigree mode) |

## Installation

```bash
# Clone the repository
git clone https://github.com/yourusername/vcf-acmg-pipeline.git
cd vcf-acmg-pipeline

# Install dependencies
pip install -r requirements-test.txt

# Download ANNOVAR database (if using ANNOVAR)
table_annovar.pl -buildver hg38 -dbtype refGene humandb/ -protocol refGene

# Download VEP cache (if using VEP)
vep_install -a cf -s homo_sapiens -y
```

## Testing

```bash
pytest -v
```

## Requirements

- Nextflow or Snakemake
- Python 3.8+
- ANNOVAR or VEP (for variant annotation)
- Python packages: pandas, numpy, pysam, Biopython

## License

MIT License

## Author

Your Name

## Citations

If you use this pipeline in your research, please cite:

- Richards et al. (2015) Standards and guidelines for the interpretation and reporting of sequence variants. Genetics in Medicine.
- ANNOVAR (for annotation)
- VEP (for annotation)
