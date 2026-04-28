#!/usr/bin/env python3
import pandas as pd
import argparse
import sys

CLINICAL_INFO = {
    'TP53': {
        'function': 'Tumor suppressor gene',
        'diseases': ['Li-Fraumeni syndrome', 'Various cancers (breast, ovarian, colon, lung, brain)', 'Chronic lymphocytic leukemia'],
        'drug_response': 'PARP inhibitors may be effective in TP53-deficient cancers',
        'interpretation': 'Loss of function variants are highly pathogenic'
    },
    'BRCA1': {
        'function': 'DNA repair, homologous recombination',
        'diseases': ['Hereditary breast and ovarian cancer', 'Triple-negative breast cancer', 'Ovarian cancer'],
        'drug_response': 'PARP inhibitors (olaparib, rucaparib) - synthetic lethality in BRCA-deficient tumors',
        'interpretation': 'BRCA1/2 variants follow autosomal dominant inheritance with incomplete penetrance'
    },
    'BRCA2': {
        'function': 'DNA repair, homologous recombination',
        'diseases': ['Hereditary breast cancer', 'Pancreatic cancer', 'Prostate cancer'],
        'drug_response': 'PARP inhibitors (olaparib, rucaparib, niraparib)',
        'interpretation': 'BRCA2 variants follow autosomal dominant inheritance with incomplete penetrance'
    },
    'MLH1': {
        'function': 'DNA mismatch repair',
        'diseases': ['Lynch syndrome (HNPCC)', 'Colorectal cancer', 'Endometrial cancer', 'Ovarian cancer'],
        'drug_response': 'Immunotherapy may be effective in MMR-deficient tumors',
        'interpretation': 'Lynch syndrome follows autosomal dominant inheritance'
    },
    'MSH2': {
        'function': 'DNA mismatch repair',
        'diseases': ['Lynch syndrome', 'Colorectal cancer', 'Endometrial cancer'],
        'drug_response': 'Immunotherapy may be effective in MMR-deficient tumors',
        'interpretation': 'Lynch syndrome follows autosomal dominant inheritance'
    },
    'APC': {
        'function': 'Wnt signaling pathway regulation',
        'diseases': ['Familial adenomatous polyposis (FAP)', 'Attenuated FAP', 'Colorectal cancer'],
        'drug_response': 'NSAIDs may reduce polyp burden',
        'interpretation': 'APC variants follow autosomal dominant inheritance with variable penetrance'
    },
    'EGFR': {
        'function': 'Receptor tyrosine kinase',
        'diseases': ['Non-small cell lung cancer', 'Glioma', 'Colorectal cancer'],
        'drug_response': 'EGFR inhibitors (erlotinib, gefitinib, osimertinib) - oncogenic addiction',
        'interpretation': 'Somatic EGFR activating mutations are targets for targeted therapy'
    },
    'LDLR': {
        'function': 'LDL cholesterol uptake',
        'diseases': ['Familial hypercholesterolemia', 'Premature cardiovascular disease'],
        'drug_response': 'Statins, PCSK9 inhibitors, LDL apheresis',
        'interpretation': 'LDLR variants follow autosomal dominant hypercholesterolemia'
    },
    'SMPD1': {
        'function': 'Sphingomyelin phosphodiesterase',
        'diseases': ['Niemann-Pick disease type A', 'Niemann-Pick disease type B'],
        'drug_response': 'No targeted therapy available; supportive care',
        'interpretation': 'SMPD1 variants follow autosomal recessive inheritance'
    },
    'F8': {
        'function': 'Coagulation factor VIII',
        'diseases': ['Hemophilia A', 'Factor VIII deficiency'],
        'drug_response': 'Factor VIII replacement therapy, emicizumab',
        'interpretation': 'F8 variants follow X-linked recessive inheritance'
    },
    'CTNND1': {
        'function': 'Cell adhesion, Wnt signaling',
        'diseases': ['Familial tooth agenesis', 'Various cancers'],
        'drug_response': 'No targeted therapy established',
        'interpretation': 'Variable expressivity and penetrance'
    }
}

ACMGP_CRITERIA_DESC = {
    'PVS1': 'Null variant (nonsense, frameshift, canonical splice site) in gene where LOF is known disease mechanism',
    'PS1': 'Same amino acid change as established pathogenic variant',
    'PS2': 'De novo (maternity and paternity confirmed)',
    'PS3': 'Functional studies show damaging effect',
    'PS4': 'Variant prevalence in affected individuals significantly exceeds controls',
    'PM1': 'Located in mutational hot spot or functional domain without benign variants',
    'PM2': 'Absent from population databases (gnomAD max AF < 0.001)',
    'PM3': 'For recessive disorders, detected in trans with pathogenic variant',
    'PM4': 'Protein length changes due to in-frame indels or stop loss',
    'PM5': 'Different missense at same position as established pathogenic variant',
    'PM6': 'De novo without confirmation of maternity and paternity',
    'PP1': 'Cosegregation with disease in multiple affected family members',
    'PP2': 'Missense variant in gene with low benign missense variation',
    'PP3': 'Multiple lines of computational evidence support damaging effect',
    'PP4': 'Phenotype or family history highly specific for gene',
    'PP5': 'Variant in gene with established clinical significance in literature',
    'BA1': 'MAF > 5% in population databases (exomes or genomes)',
    'BS1': 'MAF greater than expected for disorder',
    'BS2': 'Observed in healthy individuals with full penetrance at expected age',
    'BS3': 'Functional studies show no damaging effect',
    'BS4': 'Non-segregation with affected individuals',
    'BP1': 'Missense variant in gene known to have primarily truncating variants',
    'BP2': 'Observed in trans with established pathogenic variant',
    'BP3': 'In-frame indels in repeat region without known function',
    'BP4': 'Multiple lines of computational evidence suggest no impact',
    'BP5': 'Variant found in case with alternate molecular basis for disease',
    'BP6': 'Reputable source reports benign; no supporting data',
    'BP7': 'Silent variant with no splicing impact'
}

DISEASE_CODES = {
    'P': 'PATHOGENIC',
    'LP': 'LIKELY PATHOGENIC',
    'VUS': 'VARIANT OF UNCERTAIN SIGNIFICANCE',
    'LB': 'LIKELY BENIGN',
    'B': 'BENIGN'
}

def get_clinical_info(gene, row):
    info = CLINICAL_INFO.get(gene, {})

    if not info:
        return {
            'Gene': gene,
            'Gene_Function': 'Unknown',
            'Associated_Diseases': 'No established clinical information',
            'Drug_Response': 'No established targeted therapy',
            'Clinical_Interpretation': 'Variant requires further evaluation'
        }

    clinical_sig = row.get('ClinVar', row.get('Classification', '')).lower()

    if 'pathogenic' in clinical_sig:
        interpretation = f"PATHOGENIC - {info.get('interpretation', '')}"
    elif 'likely pathogenic' in clinical_sig:
        interpretation = f"LIKELY PATHOGENIC - {info.get('interpretation', '')}"
    elif 'uncertain' in clinical_sig:
        interpretation = f"VUS - Clinical significance pending; {info.get('function', '')} function unknown"
    elif 'benign' in clinical_sig:
        interpretation = f"BENIGN - No established clinical significance"
    else:
        interpretation = "Clinical significance undetermined"

    acmg_criteria = row.get('ACMG_Criteria', '')
    criteria_explained = []
    if acmg_criteria:
        for criterion in str(acmg_criteria).split(','):
            criterion = criterion.strip()
            if criterion in ACMGP_CRITERIA_DESC:
                criteria_explained.append(f"{criterion}: {ACMGP_CRITERIA_DESC[criterion]}")

    return {
        'Gene': gene,
        'Gene_Function': info.get('function', 'Unknown'),
        'Associated_Diseases': '; '.join(info.get('diseases', ['Unknown'])),
        'Drug_Response': info.get('drug_response', 'No established targeted therapy'),
        'ACMG_Criteria_Explanation': ' | '.join(criteria_explained) if criteria_explained else 'No criteria assigned',
        'Clinical_Interpretation': interpretation
    }

def add_clinical_interpretation(input_csv, output_csv):
    df = pd.read_csv(input_csv)

    clinical_data = []
    for _, row in df.iterrows():
        gene = row.get('Gene', '')
        clinical_info = get_clinical_info(gene, row)
        clinical_data.append(clinical_info)

    clinical_df = pd.DataFrame(clinical_data)
    result = pd.concat([df, clinical_df[[
        'Gene_Function',
        'Associated_Diseases',
        'Drug_Response',
        'ACMG_Criteria_Explanation',
        'Clinical_Interpretation'
    ]]], axis=1)

    result.to_csv(output_csv, index=False)
    print(f"Added clinical interpretation to {len(result)} variants", file=sys.stderr)
    return result

def main():
    parser = argparse.ArgumentParser(description='Add clinical interpretation to variants')
    parser.add_argument('input', help='Input CSV with filtered variants')
    parser.add_argument('output', help='Output CSV with clinical interpretation')
    args = parser.parse_args()

    add_clinical_interpretation(args.input, args.output)

if __name__ == '__main__':
    main()
