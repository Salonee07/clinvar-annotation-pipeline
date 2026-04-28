#!/usr/bin/env python3
import pytest
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'scripts'))

from fasta_to_vcf import (
    validate_sequence,
    detect_genome_type,
    normalize_chromosome_name,
    is_circular,
    find_variants,
    merge_variants,
    fasta_to_vcf,
    VALID_BASES,
    AMBIGUOUS_BASES,
    CIRCULAR_GENOMES
)

class TestValidateSequence:
    """Unit tests for sequence validation"""

    def test_valid_dna_sequence(self):
        errors, warnings = validate_sequence("ACGTACGTACGT")
        assert len(errors) == 0

    def test_ambiguous_bases_accepted(self):
        errors, warnings = validate_sequence("ACGTRYSWKMBVDHNacgt")
        assert len(errors) == 0

    def test_invalid_base_detected(self):
        errors, warnings = validate_sequence("ACGTXACGT")
        assert len(errors) >= 1

    def test_high_ambiguous_warning(self):
        errors, warnings = validate_sequence("N" * 100)
        assert len(warnings) >= 1

    def test_lowercase_accepted(self):
        errors, warnings = validate_sequence("acgtacgt")
        assert len(errors) == 0


class TestDetectGenomeType:
    """Unit tests for genome type detection"""

    def test_mitochondrion_detection(self):
        genome_type, ref = detect_genome_type("NC_012920.1", 16569)
        assert genome_type == 'mitochondrion'

    def test_mitochondrion_by_name(self):
        for name in ["MT", "chrMT", "mitochondrion", "NC_012920.1"]:
            genome_type, _ = detect_genome_type(name, 16569)
            assert genome_type == 'mitochondrion'

    def test_chloroplast_detection(self):
        for name in ["chloroplast", "plastid"]:
            genome_type, _ = detect_genome_type(name, 120000)
            assert genome_type == 'chloroplast'

    def test_nuclear_by_length(self):
        genome_type, _ = detect_genome_type("unknown", 150000000)
        assert genome_type == 'nuclear'

    def test_nuclear_chromosome(self):
        genome_type, _ = detect_genome_type("chr1", 250000000)
        assert genome_type == 'nuclear'

    def test_sex_chromosome(self):
        genome_type, _ = detect_genome_type("chrX", 150000000)
        assert genome_type == 'sex_chromosome'


class TestNormalizeChromosomeName:
    """Unit tests for chromosome name normalization"""

    def test_chr1_to_1(self):
        assert normalize_chromosome_name("chr1") == "1"

    def test_1_to_chr1(self):
        assert normalize_chromosome_name("1") == "chr1"

    def test_chrX_to_X(self):
        assert normalize_chromosome_name("chrX") == "X"

    def test_chrM_to_MT(self):
        assert normalize_chromosome_name("chrM") == "MT"

    def test_NC_number_preserved(self):
        result = normalize_chromosome_name("NC_012920.1")
        assert "NC_012920.1" in result


class TestIsCircular:
    """Unit tests for circular genome detection"""

    def test_mitochondrion_circular(self):
        assert is_circular("MT") == True
        assert is_circular("NC_012920.1") == True
        assert is_circular("chrM") == True

    def test_nuclear_not_circular(self):
        assert is_circular("1") == False
        assert is_circular("chr1") == False


class TestFindVariants:
    """Unit tests for variant finding"""

    def test_no_variant_identical(self):
        variants = find_variants("ACGTACGT", "ACGTACGT", "chr1")
        assert len(variants) == 0

    def test_snp_variant(self):
        variants = find_variants("ACGTT CGT", "ACGTACGT", "chr1")
        assert len(variants) == 1
        assert variants[0]['REF'] == 'T'
        assert variants[0]['ALT'] == 'T'

    def test_multiple_snps(self):
        variants = find_variants("ATGTTGCA", "ACGTACGT", "chr1")
        assert len(variants) >= 1

    def test_insertion(self):
        variants = find_variants("ACGTAACGT", "ACGTACGT", "chr1")
        assert len(variants) >= 1

    def test_deletion(self):
        variants = find_variants("ACGTACGT", "ACGTAACGT", "chr1")
        assert len(variants) >= 1

    def test_ambiguous_bases_ignored(self):
        variants = find_variants("ACGTRCGT", "ACGTACGT", "chr1")
        assert len(variants) == 0


class TestMergeVariants:
    """Unit tests for variant merging"""

    def test_merge_adjacent_at_same_position(self):
        variants = [
            {'CHROM': 'chr1', 'POS': 100, 'REF': 'A', 'ALT': 'G'},
            {'CHROM': 'chr1', 'POS': 100, 'REF': 'T', 'ALT': 'C'}
        ]
        merged = merge_variants(variants)
        assert len(merged) == 1
        assert merged[0]['REF'] == 'AT'
        assert merged[0]['ALT'] == 'GC'

    def test_no_merge_different_positions(self):
        variants = [
            {'CHROM': 'chr1', 'POS': 100, 'REF': 'A', 'ALT': 'G'},
            {'CHROM': 'chr1', 'POS': 101, 'REF': 'T', 'ALT': 'C'}
        ]
        merged = merge_variants(variants)
        assert len(merged) == 2


class TestFastaToVcf:
    """Integration tests for FASTA to VCF conversion"""

    def test_mitochondrion_workflow(self, tmp_path):
        fasta_content = """>MT
GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGG
"""
        fasta_file = tmp_path / "mito.fasta"
        fasta_file.write_text(fasta_content)

        output_file = tmp_path / "output.vcf"
        result = fasta_to_vcf(str(fasta_file), None, str(output_file))

        assert output_file.exists()
        content = output_file.read_text()
        assert "##fileformat=VCFv4.2" in content
        assert "MT" in content

    def test_nuclear_chromosome_workflow(self, tmp_path):
        fasta_content = """>chr1
ACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGTACGT
"""
        fasta_file = tmp_path / "nuclear.fasta"
        fasta_file.write_text(fasta_content)

        output_file = tmp_path / "output.vcf"
        result = fasta_to_vcf(str(fasta_file), None, str(output_file))

        assert output_file.exists()
        content = output_file.read_text()
        assert "#CHROM" in content

    def test_with_reference_comparison(self, tmp_path):
        fasta_content = """>query
ACGTTCGACGT
"""
        ref_content = """>query
ACGTACGACGT
"""
        fasta_file = tmp_path / "query.fasta"
        ref_file = tmp_path / "ref.fasta"
        fasta_file.write_text(fasta_content)
        ref_file.write_text(ref_content)

        output_file = tmp_path / "output.vcf"
        result = fasta_to_vcf(str(fasta_file), str(ref_file), str(output_file))

        assert output_file.exists()

    def test_auto_genome_detection(self, tmp_path):
        fasta_content = """>NC_012920.1 Homo sapiens mitochondrion
GATCACAGGTCTATCACCCTATTAACCACTCACGGGAGCTCTCCATGCATTTGGTATTTTCGTCTGGGGG
"""
        fasta_file = tmp_path / "mito.fasta"
        fasta_file.write_text(fasta_content)

        output_file = tmp_path / "output.vcf"
        result = fasta_to_vcf(str(fasta_file), None, str(output_file))

        assert output_file.exists()
        content = output_file.read_text()
        assert "MT" in content or "NC_012920.1" in content


class TestRobustGenomeHandling:
    """Tests for robust genome sequence handling"""

    def test_mixed_case_sequences(self, tmp_path):
        fasta_content = """>seq1
AcGtNcGAT
"""
        fasta_file = tmp_path / "mixed.fasta"
        fasta_file.write_text(fasta_content)

        errors, warnings = validate_sequence("AcGtNcGAT")
        assert len(errors) == 0

    def test_variant_calling_all_genome_types(self, tmp_path):
        test_cases = [
            ("mitochondrion", 16569, "MT"),
            ("nuclear", 250000000, "1"),
            ("chloroplast", 120000, "plastid")
        ]

        for genome_type, length, chrom_id in test_cases:
            genome_type_detected, _ = detect_genome_type(chrom_id, length)
            assert genome_type_detected in ['mitochondrion', 'nuclear', 'chloroplast']

    def test_indel_handling(self, tmp_path):
        query_seq = "ACGTAAACGT"
        ref_seq = "ACGTACGT"
        variants = find_variants(query_seq, ref_seq, "test")
        assert len(variants) >= 1


if __name__ == '__main__':
    pytest.main([__file__, '-v'])
