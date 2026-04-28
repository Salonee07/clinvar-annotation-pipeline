#!/usr/bin/env nextflow

nextflow.enable.dsl = 2

params.input_fasta = "input.fasta"
params.input_vcf = null
params.reference = "reference.fa"
params.outdir = "results"
params.annot_tool = "annovar"
params.cadd_min = 25
params.gnomad_max = 0.001

params.input_pedigree = null
params.genome_type = "auto"

workflow {
    if (params.input_pedigree) {
        ch_parents = Channel.fromPath(params.input_pedigree.split(',')[0])
        ch_parent2 = Channel.fromPath(params.input_pedigree.split(',')[1])
        ch_reference = params.reference ? Channel.fromPath(params.reference) : Channel.empty()

        PREDICT_CHILD(ch_parents, ch_parent2, ch_reference)

        if (params.annot_tool == "annovar") {
            annotated = ANNOVAR(PREDICT_CHILD.out.child_vcf)
        } else {
            annotated = VEP(PREDICT_CHILD.out.child_vcf)
        }

        filtered = FILTER_ACMG(annotated)
        clinical = CLINICAL_INTERPRETATION(filtered)
        REPORT(clinical)
    } else if (params.input_fasta) {
        ch_input = Channel.fromPath(params.input_fasta)
        ch_vcf = FASTA_TO_VCF(ch_input)
    } else if (params.input_vcf) {
        ch_vcf = Channel.fromPath(params.input_vcf)
    } else {
        error "Must provide either --input_pedigree, --input_fasta, or --input_vcf"
    }

    if (params.input_fasta || params.input_vcf) {
        if (params.annot_tool == "annovar") {
            annotated = ANNOVAR(ch_vcf)
        } else {
            annotated = VEP(ch_vcf)
        }

        filtered = FILTER_ACMG(annotated)
        clinical = CLINICAL_INTERPRETATION(filtered)
        REPORT(clinical)
    }
}

process FASTA_TO_VCF {
    tag "FASTA to VCF conversion"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path fasta

    output:
    path "*.vcf", emit: vcf

    script:
    """
    fasta_to_vcf.py ${fasta} ${params.reference} ${fasta.baseName}.vcf --genome-type ${params.genome_type}
    """
}

process ANNOVAR {
    tag "ANNOVAR annotation"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path vcf

    output:
    path "*.hg38_multianno.csv", emit: annotated

    script:
    """
    table_annovar.pl ${vcf} humandb/ -buildver hg38 -out ${vcf.baseName} \\
        -protocol refGene,clinvar_20240603 -operation g,f -vcfinput
    """
}

process VEP {
    tag "VEP annotation"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path vcf

    output:
    path "*_vep.vcf", emit: annotated

    script:
    """
    vep --input_file ${vcf} --output_file ${vcf.baseName}_vep.vcf \\
        --format vcf --vcf --everything --force_overwrite
    """
}

process FILTER_ACMG {
    tag "ACMG filtering"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path annotated

    output:
    path "pathogenic_variants.csv", emit: filtered

    script:
    """
    filter_acmg.py ${annotated} pathogenic_variants.csv \\
        --cadd-min ${params.cadd_min} --gnomad-max ${params.gnomad_max} \\
        --tool ${params.annot_tool}
    """
}

process REPORT {
    tag "Generate report"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path filtered

    output:
    path "acmg_report.html"

    script:
    """
    generate_report.py ${filtered} acmg_report.html
    """
}

process CLINICAL_INTERPRETATION {
    tag "Add clinical interpretation"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path filtered

    output:
    path "pathogenic_variants_clinical.csv", emit: clinical

    script:
    """
    clinical_interpretation.py ${filtered} pathogenic_variants_clinical.csv
    """
}

process PREDICT_CHILD {
    tag "Predict child genome from parents"
    publishDir "${params.outdir}", mode: 'copy'

    input:
    path parent1
    path parent2
    path reference

    output:
    path "child_genome.fasta", emit: child_fasta
    path "child_genome.vcf", emit: child_vcf
    path "disease_risk_report.json", emit: report

    script:
    """
    pedigree_inheritance.py ${parent1} ${parent2} \\
        --reference ${reference} \\
        --child-id CHILD \\
        --output child_genome.fasta \\
        --report disease_risk_report.json
    """
}
