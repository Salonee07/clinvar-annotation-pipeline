#!/usr/bin/env python3
import argparse
import sys
import os
import re
from collections import Counter

try:
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
except ImportError:
    print("Error: Biopython required. Install with: pip install Biopython", file=sys.stderr)
    sys.exit(1)

VALID_BASES = set('ACGTUNacgtun')
AMBIGUOUS_BASES = {
    'R': 'AG', 'Y': 'CT', 'S': 'GC', 'W': 'AT', 'K': 'GT', 'M': 'AC',
    'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG', 'N': 'ACGT'
}

KNOWN_CHROMOSOMES = {
    'nuclear': {
        'hg19': ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12',
                 '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', 'X', 'Y', 'MT'],
        'hg38': ['1', '2', '3', '4', '5', '6', '7', '8', '9', '10', '11', '12',
                 '13', '14', '15', '16', '17', '18', '19', '20', '21', '22', 'X', 'Y', 'MT']
    },
    'mitochondrion': {
        'rCRS': ['MT', 'NC_012920.1'],
        'GRCh38': ['MT']
    }
}

CIRCULAR_GENOMES = ['MT', 'NC_012920.1', 'chrM', 'chrMT', 'Plastid', ' chloroplast']

STRAND_CONFIGS = {
    'leading': ['+', 'forward', 'leading'],
    ' lagging': ['-', 'reverse', 'lagging'],
    'both': ['both', 'bidirectional']
}

def validate_sequence(seq):
    errors = []
    warnings = []

    seq_upper = str(seq).upper()
    invalid_positions = []
    ambiguous_count = 0

    for i, base in enumerate(seq_upper):
        if base not in VALID_BASES:
            if base in AMBIGUOUS_BASES:
                ambiguous_count += 1
            else:
                invalid_positions.append((i + 1, base))

    if invalid_positions:
        errors.append(f"Invalid bases at positions: {invalid_positions[:5]}{'...' if len(invalid_positions) > 5 else ''}")

    if ambiguous_count > len(seq) * 0.05:
        warnings.append(f"High ambiguous base content: {ambiguous_count}/{len(seq)} ({100*ambiguous_count/len(seq):.1f}%)")

    return errors, warnings

def detect_genome_type(seq_id, seq_length):
    seq_id_lower = seq_id.lower()

    if any(marker in seq_id_lower for marker in ['mito', 'mt', 'nc_012920', 'rCRS']):
        return 'mitochondrion', 'rCRS'
    elif any(marker in seq_id_lower for marker in ['chloroplast', 'plastid', 'chlp']):
        return 'chloroplast', 'plastid'
    elif any(marker in seq_id_lower for marker in ['chr', 'chromosome']):
        if any(x in seq_id_lower for x in ['x', 'y']):
            return 'sex_chromosome', 'GRCh38'
        elif seq_length > 100000000:
            return 'nuclear', 'GRCh38'
        else:
            return 'nuclear', 'GRCh38'
    elif seq_length > 1000000 and seq_length < 250000000:
        return 'nuclear', 'unknown'
    elif seq_length < 20000:
        return 'mitochondrion', 'rCRS'
    elif seq_length > 100000000:
        return 'nuclear', 'unknown'

    return 'unknown', 'unknown'

def normalize_chromosome_name(chrom, genome_type='nuclear'):
    chrom_str = str(chrom)

    patterns = [
        (r'^chr(\d+)$', r'\1'),
        (r'^chr([XYxy])$', r'\1'),
        (r'^chr(M|MT|mito)$', 'MT'),
        (r'^NC_\d+\.\d+$', lambda m: m.group(0)),
        (r'^(\d+)$', r'chr\1'),
    ]

    for pattern, replacement in patterns:
        if re.match(pattern, chrom_str):
            if callable(replacement):
                return replacement(re.match(pattern, chrom_str))
            return re.sub(pattern, replacement, chrom_str)

    return chrom_str

def is_circular(genome_type):
    return genome_type.lower() in [g.lower() for g in CIRCULAR_GENOMES]

def find_variants(query_seq, reference_seq, chrom_name='Unknown', min_variant_qual=20):
    variants = []

    if len(query_seq) != len(reference_seq):
        if len(query_seq) > len(reference_seq):
            indel_type = 'INS'
            pos = 0
            while pos < len(reference_seq) and pos < len(query_seq) and query_seq[pos] == reference_seq[pos]:
                pos += 1
            diff_len = len(query_seq) - len(reference_seq)
            ref = reference_seq[pos:pos+diff_len] if pos + diff_len <= len(reference_seq) else reference_seq[pos:]
            alt = query_seq[pos:pos+diff_len] if pos + diff_len <= len(query_seq) else query_seq[pos:]
            variants.append({
                'CHROM': chrom_name,
                'POS': pos + 1,
                'ID': '.',
                'REF': ref,
                'ALT': alt,
                'QUAL': min_variant_qual + 10,
                'FILTER': 'PASS',
                'INFO': f'INDEL;SVLEN={diff_len};SVTYPE={indel_type}'
            })
        else:
            indel_type = 'DEL'
            pos = 0
            while pos < len(query_seq) and pos < len(reference_seq) and query_seq[pos] == reference_seq[pos]:
                pos += 1
            diff_len = len(reference_seq) - len(query_seq)
            ref = reference_seq[pos:pos+diff_len]
            alt = query_seq[pos:pos+diff_len] if pos + diff_len <= len(query_seq) else ''
            variants.append({
                'CHROM': chrom_name,
                'POS': pos + 1,
                'ID': '.',
                'REF': ref,
                'ALT': alt,
                'QUAL': min_variant_qual + 10,
                'FILTER': 'PASS',
                'INFO': f'INDEL;SVLEN=-{diff_len};SVTYPE={indel_type}'
            })
        return variants

    for i in range(len(query_seq)):
        q_base = query_seq[i].upper()
        r_base = reference_seq[i].upper()

        if q_base == r_base:
            continue

        if q_base in AMBIGUOUS_BASES and r_base in AMBIGUOUS_BASES:
            continue

        if q_base in AMBIGUOUS_BASES:
            q_base = AMBIGUOUS_BASES[q_base][0]

        if r_base in AMBIGUOUS_BASES:
            continue

        if q_base not in VALID_BASES or r_base not in VALID_BASES:
            continue

        qual = min_variant_qual + 10

        variants.append({
            'CHROM': chrom_name,
            'POS': i + 1,
            'ID': '.',
            'REF': r_base,
            'ALT': q_base,
            'QUAL': qual,
            'FILTER': 'PASS',
            'INFO': f'VT=SNP'
        })

    return merge_variants(variants)

def merge_variants(variants):
    if not variants:
        return []

    merged = []
    i = 0

    while i < len(variants):
        current = variants[i]
        j = i + 1

        while j < len(variants) and variants[j]['POS'] == current['POS']:
            current['REF'] += variants[j]['REF']
            current['ALT'] += variants[j]['ALT']
            j += 1

        merged.append(current)
        i = j

    return merged

def fasta_to_vcf(query_fasta, reference_fasta=None, output_file=None, genome_type='auto'):
    queries = list(SeqIO.parse(query_fasta, "fasta"))

    if not queries:
        print("Error: No sequences found in query FASTA", file=sys.stderr)
        return 1

    if reference_fasta:
        references = list(SeqIO.parse(reference_fasta, "fasta"))
        ref_dict = {rec.id: str(rec.seq).upper() for rec in references}
    else:
        ref_dict = {}

    output_lines = [
        "##fileformat=VCFv4.2",
        "##pipeline=VCF_ACMG_Pipeline",
        f"##fileDate=20260428",
        "##INFO=<ID=VT,Number=1,Type=String,Description='Variant Type'>",
        "##INFO=<ID=SVTYPE,Number=1,Type=String,Description='Structural Variant Type'>",
        "##INFO=<ID=SVLEN,Number=1,Type=Integer,Description='Difference in length'>",
        "##FORMAT=<ID=GT,Number=1,Type=String,Description='Genotype'>",
        "##FORMAT=<ID=DP,Number=1,Type=Integer,Description='Read Depth'>",
        "##FORMAT=<ID=AF,Number=1,Type=Float,Description='Allele Frequency'>",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"
    ]

    total_variants = 0

    for query in queries:
        query_id = query.id
        query_seq = str(query.seq).upper()
        seq_length = len(query_seq)

        errors, warnings = validate_sequence(query_seq)
        if errors:
            print(f"Warning: Sequence {query_id} has validation errors: {errors}", file=sys.stderr)

        detected_genome_type = genome_type
        if detected_genome_type == 'auto':
            detected_genome_type, _ = detect_genome_type(query_id, seq_length)

        circular = is_circular(query_id)

        if query_id in ref_dict:
            reference_seq = ref_dict[query_id]
        elif len(ref_dict) == 1:
            reference_seq = list(ref_dict.values())[0]
        else:
            reference_seq = query_seq
            print(f"Warning: No reference found for {query_id}, using query as reference", file=sys.stderr)

        chrom_name = normalize_chromosome_name(query_id, detected_genome_type)

        variants = find_variants(query_seq, reference_seq, chrom_name)

        for v in variants:
            info_parts = []
            if 'VT' in v['INFO']:
                info_parts.append(f"VT={v['INFO'].split('VT=')[1].split(';')[0]}")
            if 'SVTYPE' in v['INFO']:
                svtype = v['INFO'].split('SVTYPE=')[1].split(';')[0]
                info_parts.append(f"SVTYPE={svtype}")
            if 'SVLEN' in v['INFO']:
                svlen = v['INFO'].split('SVLEN=')[1].split(';')[0]
                info_parts.append(f"SVLEN={svlen}")

            info_str = ';'.join(info_parts) if info_parts else '.'

            output_lines.append(f"{v['CHROM']}\t{v['POS']}\t{v['ID']}\t{v['REF']}\t{v['ALT']}\t{v['QUAL']}\t{v['FILTER']}\t{info_str}")

        total_variants += len(variants)

        print(f"Processed {query_id}: {len(variants)} variants detected (genome type: {detected_genome_type}, circular: {circular})",
              file=sys.stderr)

    if output_file:
        with open(output_file, 'w') as f:
            f.write('\n'.join(output_lines) + '\n')
        print(f"VCF saved to {output_file}", file=sys.stderr)

    return total_variants

def main():
    parser = argparse.ArgumentParser(
        description='Convert FASTA to VCF with robust genome handling',
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
  fasta_to_vcf.py query.fasta reference.fasta output.vcf
  fasta_to_vcf.py query.fasta -o output.vcf --genome-type mitochondria
  fasta_to_vcf.py query.fasta reference.fasta output.vcf --genome-type nuclear
        """
    )
    parser.add_argument('query', help='Query FASTA file')
    parser.add_argument('reference', nargs='?', help='Reference genome FASTA (optional)')
    parser.add_argument('-o', '--output', help='Output VCF file')
    parser.add_argument('--genome-type', default='auto',
                       choices=['auto', 'nuclear', 'mitochondrion', 'chloroplast', 'sex_chromosome'],
                       help='Genome type (auto-detect if not specified)')
    parser.add_argument('--min-qual', type=int, default=20,
                       help='Minimum variant quality score (default: 20)')

    args = parser.parse_args()

    if not os.path.exists(args.query):
        print(f"Error: Query file {args.query} not found", file=sys.stderr)
        return 1

    if args.reference and not os.path.exists(args.reference):
        print(f"Error: Reference file {args.reference} not found", file=sys.stderr)
        return 1

    result = fasta_to_vcf(
        args.query,
        args.reference,
        args.output,
        args.genome_type
    )

    print(f"Total variants detected: {result}", file=sys.stderr)
    return 0

if __name__ == '__main__':
    sys.exit(main())
