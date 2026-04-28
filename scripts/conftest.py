#!/usr/bin/env python3
import pytest
import pandas as pd
import os

@pytest.fixture
def sample_annovar_csv():
    return """CHROM,POS,REF,ALT,Gene,CLNSIG,CADD,gnomad_exom_af
chr1,11850678,C,T,TP53,Pathogenic,28,0.0001
chr3,169103481,G,A,MLH1,Likely Pathogenic,26,0.0002
chr7,117171655,T,G,EGFR,Benign,15,0.3
chr12,25215421,C,T,BRCA1,Uncertain significance,22,0.001
"""

@pytest.fixture
def sample_vep_vcf():
    return """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t11850678\t.\tC\tT\t.\t.\t.
chr3\t169103481\t.\tG\tA\t.\t.\t.
"""

@pytest.fixture
def sample_pathogenic_df():
    return pd.DataFrame([{
        'CHROM': 'chr1',
        'POS': 11850678,
        'REF': 'C',
        'ALT': 'T',
        'Gene': 'TP53',
        'CLNSIG': 'Pathogenic',
        'CADD': 28,
        'gnomad_exom_af': 0.0001
    }])

@pytest.fixture
def sample_benign_df():
    return pd.DataFrame([{
        'CHROM': 'chr1',
        'POS': 11850678,
        'REF': 'C',
        'ALT': 'T',
        'Gene': 'TP53',
        'CLNSIG': 'Benign',
        'CADD': 28,
        'gnomad_exom_af': 0.3
    }])
