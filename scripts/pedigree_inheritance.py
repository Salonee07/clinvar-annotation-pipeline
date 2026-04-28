#!/usr/bin/env python3
import argparse
import sys
import random
import os

try:
    from Bio import SeqIO
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
except ImportError:
    print("Error: Biopython required. Install with: pip install Biopython", file=sys.stderr)
    sys.exit(1)

def calculate_inheritance_probability(variant, inheritance_mode):
    if inheritance_mode == 'autosomal_dominant':
        if variant.get('is_heterozygous', False):
            return 0.5
        elif variant.get('is_homozygous_alt', False):
            return 1.0
        return 0.0

    elif inheritance_mode == 'autosomal_recessive':
        parent1 = variant.get('parent1_genotype', '')
        parent2 = variant.get('parent2_genotype', '')

        if parent1 == './.' or parent2 == './.':
            return 0.0

        alleles_p1 = parent1.split('/')
        alleles_p2 = parent2.split('/')

        child_af = 0.0

        for a1 in alleles_p1:
            for a2 in alleles_p2:
                child_gt = f"{a1}/{a2}"
                if child_gt in ['1/1', '1|1']:
                    child_af = 1.0
                elif child_gt in ['0/1', '0|1', '1/0', '1|0']:
                    child_af += 0.5

        return child_af / 1.0

    elif inheritance_mode == 'x_linked_recessive':
        child_sex = variant.get('child_sex', 'M')

        if child_sex == 'M':
            if variant.get('is_maternal', False):
                parent_gt = variant.get('parent1_genotype', '')
                if '1' in parent_gt:
                    return 0.5
            return 0.0
        else:
            parent1 = variant.get('parent1_genotype', '')
            parent2 = variant.get('parent2_genotype', '')
            if '1' in parent1 and '1' in parent2:
                return 1.0
            elif '1' in parent1 or '1' in parent2:
                return 1.0
            return 0.0

    return 0.0

def predict_child_genome(parent1_seq, parent2_seq, child_id='CHILD', recombination_rate=0.5):
    child_seq = []
    recombination_points = []

    for i in range(len(parent1_seq)):
        if random.random() < recombination_rate:
            recombination_points.append(i)

    if len(recombination_points) % 2 == 1:
        recombination_points.append(len(parent1_seq))

    current_parent = 1
    pos = 0

    while pos < len(parent1_seq):
        next_recomb = len(parent1_seq)
        for rp in recombination_points:
            if rp > pos:
                next_recomb = rp
                break

        if current_parent == 1:
            child_seq.append(parent1_seq[pos:next_recomb])
        else:
            child_seq.append(parent2_seq[pos:next_recomb])

        if next_recomb in recombination_points:
            current_parent = 2 if current_parent == 1 else 1
        pos = next_recomb

    child_full_seq = ''.join(child_seq)

    return SeqRecord(
        Seq(child_full_seq),
        id=child_id,
        description=f"Predicted child genome from Parents (recombinations: {len(recombination_points)//2})"
    )

def identify_variants(parent1_seq, parent2_seq, reference_seq):
    variants = []

    for i in range(len(parent1_seq)):
        p1_base = parent1_seq[i]
        p2_base = parent2_seq[i]
        ref_base = reference_seq[i] if i < len(reference_seq) else parent1_seq[i]

        if p1_base != ref_base:
            variants.append({
                'position': i + 1,
                'ref': ref_base,
                'alt': p1_base,
                'parent1_gt': '1',
                'parent2_gt': '0',
                'is_both_parents': False
            })

        if p2_base != ref_base and p2_base != p1_base:
            variants.append({
                'position': i + 1,
                'ref': ref_base,
                'alt': p2_base,
                'parent1_gt': '0',
                'parent2_gt': '1',
                'is_both_parents': False
            })

        if p1_base != ref_base and p2_base != ref_base and p1_base != p2_base:
            for v in variants:
                if v['position'] == i + 1 and v['alt'] != p2_base:
                    v['is_both_parents'] = True
                    v['parent1_gt'] = '1'
                    v['parent2_gt'] = '1'
                    break

    return variants

def calculate_disease_probability(variants, gene_associations):
    disease_risks = {}

    for gene, info in gene_associations.items():
        inheritance = info.get('inheritance', 'autosomal_dominant')
        base_risk = info.get('base_risk', 0.0001)

        gene_variants = [v for v in variants if v.get('gene') == gene]

        if not gene_variants:
            continue

        carrier_prob = 0.0
        affected_prob = 0.0

        for variant in gene_variants:
            if inheritance == 'autosomal_dominant':
                if variant.get('is_heterozygous', False):
                    carrier_prob = 0.5
                    affected_prob = 0.5
            elif inheritance == 'autosomal_recessive':
                if variant.get('is_homozygous_alt', False):
                    affected_prob = 0.25
                elif variant.get('is_heterozygous', False):
                    carrier_prob = 0.5
            elif inheritance == 'x_linked':
                if variant.get('is_x_linked', False):
                    if variant.get('child_sex') == 'M':
                        affected_prob = 0.5
                    else:
                        carrier_prob = 0.5

        disease_risks[gene] = {
            'disease': info.get('disease', 'Unknown'),
            'inheritance': inheritance,
            'carrier_probability': carrier_prob,
            'affected_probability': affected_prob,
            'variants_found': len(gene_variants)
        }

    return disease_risks

DISEASE_DATABASE = {
    'TP53': {
        'disease': 'Li-Fraumeni syndrome',
        'inheritance': 'autosomal_dominant',
        'base_risk': 0.0001,
        'penetrance': 0.7
    },
    'BRCA1': {
        'disease': 'Hereditary breast/ovarian cancer',
        'inheritance': 'autosomal_dominant',
        'base_risk': 0.001,
        'penetrance': 0.6
    },
    'BRCA2': {
        'disease': 'Hereditary breast cancer',
        'inheritance': 'autosomal_dominant',
        'base_risk': 0.001,
        'penetrance': 0.45
    },
    'MLH1': {
        'disease': 'Lynch syndrome',
        'inheritance': 'autosomal_dominant',
        'base_risk': 0.001,
        'penetrance': 0.5
    },
    'APC': {
        'disease': 'Familial adenomatous polyposis',
        'inheritance': 'autosomal_dominant',
        'base_risk': 0.0001,
        'penetrance': 0.8
    },
    'LDLR': {
        'disease': 'Familial hypercholesterolemia',
        'inheritance': 'autosomal_dominant',
        'base_risk': 0.002,
        'penetrance': 0.3
    },
    'F8': {
        'disease': 'Hemophilia A',
        'inheritance': 'x_linked',
        'base_risk': 0.0001,
        'penetrance': 0.8
    }
}

def analyze_parents_and_predict_child(parent1_fasta, parent2_fasta, reference_fasta=None, child_id='CHILD'):
    parent1 = list(SeqIO.parse(parent1_fasta, "fasta"))[0]
    parent2 = list(SeqIO.parse(parent2_fasta, "fasta"))[0]

    if reference_fasta:
        reference = list(SeqIO.parse(reference_fasta, "fasta"))[0]
        ref_seq = str(reference.seq).upper()
    else:
        ref_seq = str(parent1.seq).upper()

    p1_seq = str(parent1.seq).upper()
    p2_seq = str(parent2.seq).upper()

    variants = identify_variants(p1_seq, p2_seq, ref_seq)

    child = predict_child_genome(p1_seq, p2_seq, child_id)

    disease_risks = calculate_disease_probability(variants, DISEASE_DATABASE)

    return {
        'child_genome': child,
        'variants': variants,
        'disease_risks': disease_risks,
        'parent1_id': parent1.id,
        'parent2_id': parent2.id
    }

def main():
    parser = argparse.ArgumentParser(description='Predict child genome from parents')
    parser.add_argument('parent1', help='Parent 1 FASTA file')
    parser.add_argument('parent2', help='Parent 2 FASTA file')
    parser.add_argument('--reference', help='Reference genome FASTA (optional)')
    parser.add_argument('--child-id', default='CHILD', help='Child sample ID')
    parser.add_argument('--output', help='Output FASTA file for child genome')
    parser.add_argument('--report', help='Output JSON report file')
    args = parser.parse_args()

    result = analyze_parents_and_predict_child(
        args.parent1, args.parent2, args.reference, args.child_id
    )

    if args.output:
        SeqIO.write(result['child_genome'], args.output, "fasta")
        print(f"Child genome saved to {args.output}", file=sys.stderr)

    if args.report:
        import json
        with open(args.report, 'w') as f:
            report_data = {
                'child_id': args.child_id,
                'parent1_id': result['parent1_id'],
                'parent2_id': result['parent2_id'],
                'variants_found': len(result['variants']),
                'disease_risks': result['disease_risks']
            }
            json.dump(report_data, f, indent=2)
        print(f"Disease risk report saved to {args.report}", file=sys.stderr)

    print(f"\nPredicted child genome for {args.child_id}")
    print(f"Parent 1: {result['parent1_id']}")
    print(f"Parent 2: {result['parent2_id']}")
    print(f"Total variants identified: {len(result['variants'])}")
    print("\nDisease Risk Assessment:")
    for gene, risk in result['disease_risks'].items():
        print(f"  {gene}: {risk['disease']}")
        print(f"    Carrier probability: {risk['carrier_probability']:.1%}")
        print(f"    Affected probability: {risk['affected_probability']:.1%}")

if __name__ == '__main__':
    main()
