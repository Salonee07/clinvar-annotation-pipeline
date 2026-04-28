#!/usr/bin/env python3
import pandas as pd
import argparse
import sys

CRITERIA = {
    'P': 'Pathogenic',
    'LP': 'Likely Pathogenic',
    'VUS': 'Variant of Uncertain Significance',
    'LB': 'Likely Benign',
    'B': 'Benign'
}

def load_annotated_vcf(annovar_csv):
    df = pd.read_csv(annovar_csv)
    return df

def load_vep_vcf(vep_csv):
    df = pd.read_csv(vep_csv, sep='\t', comment='#', header=None,
                     names=['CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO'])
    return df

def filter_by_acmg(df, min_cadd=25, max_gnomad=0.001, include_vus=False):
    filtered = []

    for _, row in df.iterrows():
        clinvar = str(row.get('CLNSIG', '')).lower()
        cadd = float(row.get('CADD', 0))
        gnomad = float(row.get('gnomad_exom_af', 0))

        is_pathogenic = clinvar in ['pathogenic', 'likely pathogenic']
        is_likely_benign = clinvar in ['likely benign', 'benign']

        if is_likely_benign:
            continue

        if not is_pathogenic and not (include_vus and 'uncertain' in clinvar):
            continue

        if gnomad > max_gnomad and gnomad != '.':
            continue

        if cadd < min_cadd and cadd != '.':
            continue

        criteria = []
        if is_pathogenic:
            criteria.append('PS' if cadd >= min_cadd else 'PM')
        if gnomad == 0 or gnomad == '.':
            criteria.append('PP1')
        if cadd >= min_cadd:
            criteria.append('BA1')

        filtered.append({
            'CHROM': row.get('CHROM', row.get('#CHROM', '')),
            'POS': row.get('POS', ''),
            'REF': row.get('REF', ''),
            'ALT': row.get('ALT', ''),
            'Gene': row.get('Gene', ''),
            'ClinVar': clinvar,
            'CADD': cadd,
            'gnomAD': gnomad,
            'ACMG_Criteria': ','.join(criteria),
            'Classification': clinvar if clinvar else 'VUS'
        })

    return pd.DataFrame(filtered)

def main():
    parser = argparse.ArgumentParser(description='Filter variants by ACMG criteria')
    parser.add_argument('input', help='Annotated VCF/CSV file')
    parser.add_argument('output', help='Output CSV file')
    parser.add_argument('--cadd-min', type=float, default=25)
    parser.add_argument('--gnomad-max', type=float, default=0.001)
    parser.add_argument('--include-vus', action='store_true')
    parser.add_argument('--tool', default='annovar', choices=['annovar', 'vep'])

    args = parser.parse_args()

    if args.tool == 'annovar':
        df = load_annotated_vcf(args.input)
    else:
        df = load_vep_vcf(args.input)

    result = filter_by_acmg(df, min_cadd=args.cadd_min, max_gnomad=args.gnomad_max,
                           include_vus=args.include_vus)

    result.to_csv(args.output, index=False)
    print(f"Found {len(result)} pathogenic/likely pathogenic variants", file=sys.stderr)

if __name__ == '__main__':
    main()
