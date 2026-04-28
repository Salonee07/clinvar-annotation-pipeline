# VCF ACMG Annotation Pipeline

Supports Nextflow and Snakemake workflows for annotating VCF files with ANNOVAR or VEP, filtering pathogenic variants based on ACMG criteria, generating clinical interpretations, converting FASTA sequences to VCF, and pedigree analysis. Designed to work robustly with all genome types.

## Supported Genome Types

| Genome Type | Examples | Circular | Auto-Detection |
|------------|----------|----------|----------------|
| Nuclear DNA | chr1-chr22, X, Y, MT | No | By length (1-250Mb) |
| Mitochondrion | MT, NC_012920.1, chrM | Yes | By name/length (~16.5kb) |
| Chloroplast | Plastid sequences | Yes | By name |
| Sex chromosomes | chrX, chrY | No | By chromosome name |

## Requirements

- **Nextflow** (for Nextflow workflow) OR **Snakemake** (for Snakemake workflow)
- **ANNOVAR** or **VEP** for variant annotation
- Python 3.8+ with pandas, pysam, Biopython

## Usage

### Nextflow

```bash
# From VCF
nextflow run main.nf --input_vcf input.vcf --annot_tool annovar

# From FASTA (auto-detect genome type)
nextflow run main.nf --input_fasta input.fasta --reference reference.fa

# From FASTA with custom annotation tool
nextflow run main.nf --input_fasta input.fasta --reference reference.fa --annot_tool vep

# Specify genome type explicitly
nextflow run main.nf --input_fasta mitochondria.fasta --genome-type mitochondrion

# Pedigree analysis (predict child from parents)
nextflow run main.nf --input_pedigree parent1.fasta,parent2.fasta --reference reference.fa
```

### Snakemake

```bash
snakemake -j 4
```

## Pipeline Steps

1. **FASTA → VCF** (optional, if using FASTA input)
   - Automatic genome type detection
   - Handles nuclear, mitochondrial, chloroplast, and sex chromosome sequences
   - Validates sequence quality and reports warnings for ambiguous bases
2. **Pedigree Analysis** (optional, if using --input_pedigree)
   - Child genome prediction with recombination modeling
   - Disease risk probability calculation
3. **VCF Annotation** (ANNOVAR or VEP)
4. **ACMG Filtering** (CADD ≥ 25, gnomAD < 0.001, ClinVar pathogenic/likely pathogenic)
5. **Clinical Interpretation** (gene function, diseases, drug response, ACMG criteria explanation)
6. **HTML Report Generation**

## Pedigree Analysis

The pipeline supports predicting a child's genome from two parental genomes:

**Input:** Two parent FASTA files (comma-separated)
**Output:**
- `child_genome.fasta` - Predicted child genome sequence
- `child_genome.vcf` - Child variants in VCF format
- `disease_risk_report.json` - Disease inheritance probabilities

**Inheritance modes supported:**
- Autosomal dominant (50% carrier probability)
- Autosomal recessive (25% affected if both parents carriers)
- X-linked recessive (affected males)

## Clinical Interpretation Features

Each variant receives detailed clinical annotation including:
- **Gene Function**: Biological role of the gene
- **Associated Diseases**: Known disease associations (e.g., hereditary cancers, metabolic disorders)
- **Drug Response**: Targeted therapies and their efficacy
- **ACMG Criteria Explanation**: Detailed description of each ACMG criteria met
- **Clinical Interpretation**: Overall pathogenicity assessment with inheritance patterns

## ACMG Criteria Implemented

| Criteria | Description |
|----------|-------------|
| PVS1 | Null variant in gene where LOF is known mechanism |
| PS1 | Same amino acid change as established pathogenic variant |
| PM2 | Absent from population databases (gnomAD < 0.001) |
| PP1 | Cosegregation with disease in multiple affected relatives |
| BA1 | MAF > 5% in population databases |

## Output

- `pathogenic_variants.csv` - Filtered variants meeting ACMG criteria
- `pathogenic_variants_clinical.csv` - Variants with clinical interpretation
- `acmg_report.html` - HTML report with all clinical details
- `child_genome.fasta` - Predicted child genome (pedigree mode)
- `child_genome.vcf` - Child variants (pedigree mode)
- `disease_risk_report.json` - Disease probabilities (pedigree mode)

## Testing

```bash
cd vcf_acmg_pipeline
pip install -r requirements-test.txt
pytest
```

## Configuration

Edit `nextflow.config` or `Snakefile` to adjust:
- CADD score threshold (default: 25)
- gnomAD maximum allele frequency (default: 0.001)
- Annotation tool (annovar or vep)
- Genome type (auto, nuclear, mitochondrion, chloroplast, sex_chromosome)
