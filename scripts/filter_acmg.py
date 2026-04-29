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
        clinvar_raw = str(row.get('CLNSIG', ''))
        clinvar = clinvar_raw.lower()
        clinvar_clean = clinvar_raw.title() if clinvar_raw else 'VUS'

        cadd_val = row.get('CADD', 0)
        if cadd_val == '.' or cadd_val == '' or pd.isna(cadd_val):
            cadd = 0
        else:
            try:
                cadd = float(cadd_val)
            except (ValueError, TypeError):
                cadd = 0

        gnomad_val = row.get('gnomad_exom_af', 0)
        if gnomad_val == '.' or gnomad_val == '' or pd.isna(gnomad_val):
            gnomad = 0
        else:
            try:
                gnomad = float(gnomad_val)
            except (ValueError, TypeError):
                gnomad = 0

        is_pathogenic = clinvar in ['pathogenic', 'likely pathogenic']
        is_likely_benign = clinvar in ['likely benign', 'benign']
        is_vus = clinvar == '' or 'uncertain' in clinvar

        if is_likely_benign:
            continue

        if is_pathogenic:
            pass
        elif is_likely_benign:
            continue
        elif is_vus:
            pass
        elif clinvar == '':
            pass
        else:
            continue

        if gnomad > max_gnomad and gnomad != 0:
            continue

        if cadd < min_cadd and cadd != 0:
            continue

        criteria = []
        if is_pathogenic:
            criteria.append('PS' if cadd >= min_cadd else 'PM')
        if gnomad == 0:
            criteria.append('PP1')
        if cadd >= min_cadd:
            criteria.append('BA1')

        filtered.append({
            'CHROM': row.get('CHROM', row.get('#CHROM', '')),
            'POS': row.get('POS', ''),
            'REF': row.get('REF', ''),
            'ALT': row.get('ALT', ''),
            'Gene': row.get('Gene', ''),
            'ClinVar': clinvar_clean,
            'CADD': cadd,
            'gnomAD': gnomad,
            'ACMG_Criteria': ','.join(criteria),
            'Classification': clinvar_clean if clinvar else 'VUS'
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
