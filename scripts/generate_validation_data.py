#!/usr/bin/env python3
"""
Validation Test Data Generator
Creates test data with known variants for pipeline validation
"""

import argparse
import random

TRUTH_SET_VARIANTS = [
    # Pathogenic variants (should be detected)
    {'chrm': '17', 'pos': 43044295, 'ref': 'C', 'alt': 'T', 'gene': 'TP53', 'cadd': 32, 'gnomad': 0.0001, 'clinsig': 'Pathogenic', 'disease': 'Li-Fraumeni syndrome'},
    {'chrm': '17', 'pos': 41244926, 'ref': 'G', 'alt': 'A', 'gene': 'BRCA1', 'cadd': 35, 'gnomad': 0.00001, 'clinsig': 'Pathogenic', 'disease': 'Hereditary breast/ovarian cancer'},
    {'chrm': '13', 'pos': 32914439, 'ref': 'A', 'alt': 'G', 'gene': 'BRCA2', 'cadd': 30, 'gnomad': 0.00005, 'clinsig': 'Pathogenic', 'disease': 'Hereditary breast cancer'},
    {'chrm': '3', 'pos': 37091748, 'ref': 'C', 'alt': 'T', 'gene': 'MLH1', 'cadd': 28, 'gnomad': 0.0002, 'clinsig': 'Pathogenic', 'disease': 'Lynch syndrome'},
    {'chrm': '5', 'pos': 112775846, 'ref': 'G', 'alt': 'A', 'gene': 'APC', 'cadd': 33, 'gnomad': 0.00001, 'clinsig': 'Pathogenic', 'disease': 'Familial adenomatous polyposis'},
    {'chrm': '19', 'pos': 11092918, 'ref': 'C', 'alt': 'T', 'gene': 'LDLR', 'cadd': 29, 'gnomad': 0.0001, 'clinsig': 'Pathogenic', 'disease': 'Familial hypercholesterolemia'},
    {'chrm': 'X', 'pos': 154435000, 'ref': 'G', 'alt': 'A', 'gene': 'F8', 'cadd': 31, 'gnomad': 0.0002, 'clinsig': 'Pathogenic', 'disease': 'Hemophilia A'},

    # Benign variants (should be filtered out)
    {'chrm': '17', 'pos': 43050000, 'ref': 'A', 'alt': 'G', 'gene': 'TP53', 'cadd': 2, 'gnomad': 0.25, 'clinsig': 'Benign', 'disease': 'None'},
    {'chrm': '17', 'pos': 41246000, 'ref': 'T', 'alt': 'C', 'gene': 'BRCA1', 'cadd': 1, 'gnomad': 0.15, 'clinsig': 'Benign', 'disease': 'None'},
    {'chrm': '13', 'pos': 32915000, 'ref': 'C', 'alt': 'T', 'gene': 'BRCA2', 'cadd': 3, 'gnomad': 0.30, 'clinsig': 'Benign', 'disease': 'None'},

    # VUS (Variant of Uncertain Significance)
    {'chrm': '17', 'pos': 43048000, 'ref': 'G', 'alt': 'T', 'gene': 'TP53', 'cadd': 18, 'gnomad': 0.001, 'clinsig': 'Uncertain significance', 'disease': 'Unknown'},
    {'chrm': '17', 'pos': 41247000, 'ref': 'A', 'alt': 'C', 'gene': 'BRCA1', 'cadd': 15, 'gnomad': 0.002, 'clinsig': 'Uncertain significance', 'disease': 'Unknown'},
]

def generate_vcf_content(variants, output_file):
    with open(output_file, 'w') as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("##reference=GRCh38\n")
        f.write("##INFO=<ID=GENE,Number=1,Type=String,Description='Gene Name'>\n")
        f.write("##INFO=<ID=CADD,Number=1,Type=Float,Description='CADD Score'>\n")
        f.write("##INFO=<ID=GNOMAD_AF,Number=1,Type=Float,Description='gnomAD Allele Frequency'>\n")
        f.write("##INFO=<ID=CLNSIG,Number=1,Type=String,Description='ClinVar Significance'>\n")
        f.write("##INFO=<ID=DISEASE,Number=1,Type=String,Description='Associated Disease'>\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

        for v in variants:
            info = f"GENE={v['gene']};CADD={v['cadd']};GNOMAD_AF={v['gnomad']};CLNSIG={v['clinsig']};DISEASE={v['disease']}"
            f.write(f"{v['chrm']}\t{v['pos']}\t.\t{v['ref']}\t{v['alt']}\t.\tPASS\t{info}\n")

def generate_fasta_content(variants, output_file):
    sequences = {}

    for v in variants:
        chrom = f"chr{v['chrm']}"
        if chrom not in sequences:
            sequences[chrom] = ['A'] * 1000000

        pos = v['pos'] - 1
        if pos < len(sequences[chrom]):
            sequences[chrom][pos] = v['alt']

    with open(output_file, 'w') as f:
        for chrom, seq in sequences.items():
            f.write(f">{chrom}\n")
            for i in range(0, len(seq), 60):
                f.write(''.join(seq[i:i+60]) + '\n')

def generate_pedigree_data(output_dir):
    parent1_variants = [
        {'chrm': '17', 'pos': 43044295, 'ref': 'C', 'alt': 'T', 'gene': 'TP53'},
    ]

    parent2_variants = [
        {'chrm': '17', 'pos': 43044295, 'ref': 'C', 'alt': 'C', 'gene': 'TP53'},
    ]

    with open(f"{output_dir}/parent1_validation.fasta", 'w') as f:
        f.write(">PARENT1\n")
        seq = ['A'] * 1000
        seq[500] = 'T'
        for i in range(0, len(seq), 60):
            f.write(''.join(seq[i:i+60]) + '\n')

    with open(f"{output_dir}/parent2_validation.fasta", 'w') as f:
        f.write(">PARENT2\n")
        seq = ['A'] * 1000
        for i in range(0, len(seq), 60):
            f.write(''.join(seq[i:i+60]) + '\n')

def generate_edge_case_files(output_dir):
    with open(f"{output_dir}/empty.vcf", 'w') as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")

    with open(f"{output_dir}/mitochondria.fasta", 'w') as f:
        f.write(">NC_012920.1 Homo sapiens mitochondrion\n")
        f.write("GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGG\n")
        f.write("GTATGCACGCGATAGCATTGCGAGACGCTGGAGCCGGAGCACCCTATGTCGCAGTATCTGTCTTTGATTC\n")

    with open(f"{output_dir}/ambiguous_bases.fasta", 'w') as f:
        f.write(">test_seq\n")
        f.write("ACGTRYSWKMBVDHNACGTNNNACGTTTTT\n")

    with open(f"{output_dir}/multi_allelic.vcf", 'w') as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        f.write("chr1\t100\t.\tA\tG,T\t.\tPASS\tGENE=TEST\n")

    with open(f"{output_dir}/no_annotations.vcf", 'w') as f:
        f.write("##fileformat=VCFv4.2\n")
        f.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        f.write("chr1\t100\t.\tC\tT\t.\tPASS\t.\n")

def main():
    parser = argparse.ArgumentParser(description='Generate validation test data')
    parser.add_argument('--output-dir', default='test_data/validation',
                       help='Output directory for test data')
    parser.add_argument('--all', action='store_true',
                       help='Generate all test datasets')

    args = parser.parse_args()

    import os
    os.makedirs(args.output_dir, exist_ok=True)

    print("Generating validation test data...")

    generate_vcf_content(TRUTH_SET_VARIANTS, f"{args.output_dir}/truth_set.vcf")
    print(f"  Created: {args.output_dir}/truth_set.vcf ({len(TRUTH_SET_VARIANTS)} variants)")

    generate_fasta_content(TRUTH_SET_VARIANTS, f"{args.output_dir}/truth_set.fasta")
    print(f"  Created: {args.output_dir}/truth_set.fasta")

    generate_pedigree_data(args.output_dir)
    print(f"  Created: {args.output_dir}/parent1_validation.fasta")
    print(f"  Created: {args.output_dir}/parent2_validation.fasta")

    generate_edge_case_files(args.output_dir)
    print(f"  Created: {args.output_dir}/empty.vcf")
    print(f"  Created: {args.output_dir}/mitochondria.fasta")
    print(f"  Created: {args.output_dir}/ambiguous_bases.fasta")
    print(f"  Created: {args.output_dir}/multi_allelic.vcf")
    print(f"  Created: {args.output_dir}/no_annotations.vcf")

    print("\nValidation data generation complete!")
    print(f"\nRun validation with:")
    print(f"  python scripts/validate_pipeline.py --all")
    print(f"\nOr run specific tests:")
    print(f"  python scripts/validate_pipeline.py --tests unit_tests integration_tests truth_set_validation")

if __name__ == '__main__':
    main()
