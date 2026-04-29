#!/usr/bin/env python3
import pytest
import pandas as pd
import numpy as np
import sys
import os
from io import StringIO

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'scripts'))

from filter_acmg import (
    load_annotated_vcf,
    load_vep_vcf,
    filter_by_acmg,
    CRITERIA
)


class TestLoadAnnotatedVcf:
    """Unit tests for loading ANNOVAR annotated files"""

    def test_load_valid_annovar_csv(self, tmp_path):
        csv_content = """CHROM,POS,REF,ALT,Gene,CLNSIG,CADD,gnomad_exom_af
chr1,11850678,C,T,TP53,Pathogenic,28,0.0001
chr3,169103481,G,A,MLH1,Likely Pathogenic,26,0.0002
"""
        vcf_file = tmp_path / "test.csv"
        vcf_file.write_text(csv_content)

        df = load_annotated_vcf(str(vcf_file))
        assert len(df) == 2
        assert df['Gene'].iloc[0] == 'TP53'

    def test_load_empty_file(self, tmp_path):
        vcf_file = tmp_path / "empty.csv"
        vcf_file.write_text("CHROM,POS,REF,ALT\n")

        df = load_annotated_vcf(str(vcf_file))
        assert len(df) == 0


class TestLoadVepVcf:
    """Unit tests for loading VEP annotated files"""

    def test_load_valid_vep_vcf(self, tmp_path):
        vcf_content = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t11850678\t.\tC\tT\t.\t.\t.
chr3\t169103481\t.\tG\tA\t.\t.\t.
"""
        vcf_file = tmp_path / "test.vcf"
        vcf_file.write_text(vcf_content)

        df = load_vep_vcf(str(vcf_file))
        assert len(df) == 2


class TestFilterByAcmg:
    """Unit tests for ACMG filtering logic"""

    def test_pathogenic_variant_passed(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Pathogenic',
            'CADD': 28,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 1
        assert result['Classification'].iloc[0] == 'Pathogenic'

    def test_benign_variant_filtered(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Benign',
            'CADD': 28,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 0

    def test_high_gnomad_filtered(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Pathogenic',
            'CADD': 28,
            'gnomad_exom_af': 0.05
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 0

    def test_low_cadd_filtered(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Pathogenic',
            'CADD': 10,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 0

    def test_include_vus(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Uncertain significance',
            'CADD': 28,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001, include_vus=True)
        assert len(result) == 1

    def test_acmg_criteria_assigned(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Pathogenic',
            'CADD': 28,
            'gnomad_exom_af': 0.0
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert 'PS' in result['ACMG_Criteria'].iloc[0] or 'BA1' in result['ACMG_Criteria'].iloc[0]


class TestRealWorldNoisyData:
    """Unit tests to detect real-world noisy data"""

    def test_missing_values_handled(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Pathogenic',
            'CADD': '.',
            'gnomad_exom_af': '.'
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 1

    def test_mixed_case_clinsig(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'PATHOGENIC',
            'CADD': 28,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 1

    def test_chr_prefix_handling(self):
        df = pd.DataFrame([{
            'CHROM': '1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Pathogenic',
            'CADD': 28,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 1

    def test_numeric_strings_handled(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Pathogenic',
            'CADD': '28.5',
            'gnomad_exom_af': '0.0001'
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 1
        assert result['CADD'].iloc[0] == 28.5

    def test_mult_allele_format(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T,G',
            'Gene': 'TP53',
            'CLNSIG': 'Pathogenic',
            'CADD': 28,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 1

    def test_empty_string_clinsig(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': '',
            'CADD': 28,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 1
        assert result['Classification'].iloc[0] == 'VUS'

    def test_very_large_cadd_score(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Pathogenic',
            'CADD': 99,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 1
        assert result['CADD'].iloc[0] == 99

    def test_negative_coordinates(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': -1,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53',
            'CLNSIG': 'Pathogenic',
            'CADD': 28,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 1

    def test_unicode_in_gene_names(self):
        df = pd.DataFrame([{
            'CHROM': 'chr1',
            'POS': 11850678,
            'REF': 'C',
            'ALT': 'T',
            'Gene': 'TP53\u00B2',
            'CLNSIG': 'Pathogenic',
            'CADD': 28,
            'gnomad_exom_af': 0.0001
        }])

        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)
        assert len(result) == 1


class TestCriteriaConstants:
    """Test ACMG criteria constants are defined"""

    def test_criteria_defined(self):
        assert 'P' in CRITERIA
        assert 'LP' in CRITERIA
        assert 'VUS' in CRITERIA
        assert 'LB' in CRITERIA
        assert 'B' in CRITERIA


class TestIntegration:
    """Integration tests for module connections"""

    def test_full_pipeline_annovar(self, tmp_path):
        csv_content = """CHROM,POS,REF,ALT,Gene,CLNSIG,CADD,gnomad_exom_af
chr1,11850678,C,T,TP53,Pathogenic,28,0.0001
chr3,169103481,G,A,MLH1,Likely Pathogenic,26,0.0002
chr7,117171655,T,G,EGFR,Benign,15,0.3
"""
        input_file = tmp_path / "test.csv"
        output_file = tmp_path / "output.csv"
        input_file.write_text(csv_content)

        df = load_annotated_vcf(str(input_file))
        result = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)

        assert len(result) == 2
        assert 'Pathogenic' in result['Classification'].values or 'pathogenic' in result['Classification'].values
        assert 'Likely Pathogenic' in result['Classification'].values or 'Likely pathogenic' in result['Classification'].values

        result.to_csv(str(output_file), index=False)
        assert output_file.exists()

    def test_full_pipeline_vep(self, tmp_path):
        vcf_content = """##fileformat=VCFv4.2
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO
chr1\t11850678\t.\tC\tT\t.\t.\t.
chr3\t169103481\t.\tG\tA\t.\t.\t.
"""
        input_file = tmp_path / "test.vcf"
        input_file.write_text(vcf_content)

        df = load_vep_vcf(str(input_file))
        assert len(df) == 2
        assert 'CHROM' in df.columns

    def test_filter_then_report_pipeline(self, tmp_path):
        csv_content = """CHROM,POS,REF,ALT,Gene,CLNSIG,CADD,gnomad_exom_af
chr1,11850678,C,T,TP53,Pathogenic,28,0.0001
"""
        input_file = tmp_path / "filtered.csv"
        output_html = tmp_path / "report.html"
        input_file.write_text(csv_content)

        df = load_annotated_vcf(str(input_file))
        filtered = filter_by_acmg(df, min_cadd=25, max_gnomad=0.001)

        assert len(filtered) == 1

        from generate_report import generate_html_report
        generate_html_report(str(input_file), str(output_html))
        assert output_html.exists()
        assert '<html>' in output_html.read_text()


if __name__ == '__main__':
    pytest.main([__file__, '-v'])
