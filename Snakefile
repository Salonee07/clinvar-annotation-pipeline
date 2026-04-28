workflow:
    input_fasta: "input.fasta"
    reference: "reference.fa"
    outdir: "results"
    annot_tool: "annovar"
    cadd_min: 25
    gnomad_max: 0.001

rules:
    convert_fasta_to_vcf:
        input: "input.fasta"
        output: "results/input.vcf"
        script: "fasta_to_vcf.py"
        params:
            reference: "reference.fa"

    annotate_vcf_annovar:
        input: "results/input.vcf"
        output: "results/input.hg38_multianno.csv"
        script: "annovar.py"
        params:
            reference: "reference.fa"

    annotate_vcf_vep:
        input: "results/input.vcf"
        output: "results/input_vep.vcf"
        script: "vep.py"

    filter_acmg:
        input: "results/input.hg38_multianno.csv"
        output: "results/pathogenic_variants.csv"
        script: "filter_acmg.py"
        params:
            cadd_min: 25
            gnomad_max: 0.001

    generate_report:
        input: "results/pathogenic_variants.csv"
        output: "results/acmg_report.html"
        script: "generate_report.py"
