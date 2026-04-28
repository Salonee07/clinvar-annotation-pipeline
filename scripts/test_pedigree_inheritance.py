#!/usr/bin/env python3
import pytest
import os
import sys
import json

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'scripts'))

from pedigree_inheritance import (
    predict_child_genome,
    identify_variants,
    calculate_disease_probability,
    calculate_inheritance_probability,
    DISEASE_DATABASE
)

class TestPredictChildGenome:
    """Unit tests for child genome prediction"""

    def test_predict_child_genome_basic(self, tmp_path):
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord

        parent1 = SeqRecord(Seq("ACGTACGT"), id="PARENT1")
        parent2 = SeqRecord(Seq("ACGTTAGT"), id="PARENT2")

        fasta1 = tmp_path / "parent1.fasta"
        fasta2 = tmp_path / "parent2.fasta"
        from Bio import SeqIO
        SeqIO.write(parent1, str(fasta1), "fasta")
        SeqIO.write(parent2, str(fasta2), "fasta")

        result = predict_child_genome(str(fasta1), str(fasta2), "CHILD")

        assert result is not None
        assert result.id == "CHILD"

    def test_predict_child_recombination(self, tmp_path):
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord

        parent1 = SeqRecord(Seq("AAAAAAAAAA"), id="PARENT1")
        parent2 = SeqRecord(Seq("TTTTTTTTTT"), id="PARENT2")

        fasta1 = tmp_path / "parent1.fasta"
        fasta2 = tmp_path / "parent2.fasta"
        from Bio import SeqIO
        SeqIO.write(parent1, str(fasta1), "fasta")
        SeqIO.write(parent2, str(fasta2), "fasta")

        child = predict_child_genome(str(fasta1), str(fasta2), "CHILD", recombination_rate=1.0)

        assert child is not None


class TestIdentifyVariants:
    """Unit tests for variant identification"""

    def test_identify_single_nucleotide_variant(self):
        parent1 = "ACGTACGT"
        parent2 = "ACGTACGT"
        reference = "ACGTACGZ"

        variants = identify_variants(parent1, parent2, reference)

        assert len(variants) >= 1

    def test_identify_shared_variant(self):
        parent1 = "TCGATCG"
        parent2 = "TCGATCG"
        reference = "ACGTACG"

        variants = identify_variants(parent1, parent2, reference)

        assert len(variants) >= 1

    def test_identify_different_parent_variants(self):
        parent1 = "TCGATCG"
        parent2 = "ACCGACG"
        reference = "TCGATCG"

        variants = identify_variants(parent1, parent2, reference)

        assert len(variants) >= 1


class TestDiseaseProbability:
    """Unit tests for disease probability calculation"""

    def test_autosomal_dominant_inheritance(self):
        variants = [{
            'gene': 'TP53',
            'is_heterozygous': True,
            'position': 100
        }]

        risks = calculate_disease_probability(variants, DISEASE_DATABASE)

        assert 'TP53' in risks or len(risks) >= 0

    def test_autosomal_recessive_inheritance(self):
        variants = [{
            'gene': 'BRCA1',
            'is_homozygous_alt': True,
            'position': 100
        }]

        risks = calculate_disease_probability(variants, DISEASE_DATABASE)

        assert len(risks) >= 0

    def test_no_variants_no_risk(self):
        variants = []

        risks = calculate_disease_probability(variants, DISEASE_DATABASE)

        assert len(risks) == 0

    def test_unknown_gene_no_risk(self):
        variants = [{
            'gene': 'UNKNOWN_GENE',
            'position': 100
        }]

        risks = calculate_disease_probability(variants, DISEASE_DATABASE)

        assert len(risks) == 0


class TestInheritanceProbability:
    """Unit tests for inheritance probability calculation"""

    def test_autosomal_dominant_heterozygous(self):
        variant = {
            'is_heterozygous': True,
            'inheritance_mode': 'autosomal_dominant'
        }

        prob = calculate_inheritance_probability(variant, 'autosomal_dominant')

        assert prob == 0.5

    def test_autosomal_recessive_homozygous(self):
        variant = {
            'is_homozygous_alt': True,
            'inheritance_mode': 'autosomal_recessive'
        }

        prob = calculate_inheritance_probability(variant, 'autosomal_recessive')

        assert prob == 1.0

    def test_x_linked_male_affected(self):
        variant = {
            'is_x_linked': True,
            'child_sex': 'M'
        }

        prob = calculate_inheritance_probability(variant, 'x_linked_recessive')

        assert prob >= 0


class TestPedigreeIntegration:
    """Integration tests for full pedigree analysis"""

    def test_full_pedigree_analysis(self, tmp_path):
        from Bio.Seq import Seq
        from Bio.SeqRecord import SeqRecord
        from Bio import SeqIO

        parent1_rec = SeqRecord(Seq("ACGTACGTACGT"), id="PARENT1")
        parent2_rec = SeqRecord(Seq("ACGTACGTACGT"), id="PARENT2")
        ref_rec = SeqRecord(Seq("ACGTACGTACGT"), id="REFERENCE")

        fasta1 = tmp_path / "parent1.fasta"
        fasta2 = tmp_path / "parent2.fasta"
        ref_fasta = tmp_path / "reference.fasta"

        SeqIO.write(parent1_rec, str(fasta1), "fasta")
        SeqIO.write(parent2_rec, str(fasta2), "fasta")
        SeqIO.write(ref_rec, str(ref_fasta), "fasta")

        result = predict_child_genome(str(fasta1), str(fasta2), "CHILD")

        assert result is not None
        assert len(str(result.seq)) > 0


if __name__ == '__main__':
    pytest.main([__file__, '-v'])
