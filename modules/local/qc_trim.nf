// FastQC nos FASTQ brutos + fastp (adaptadores por detecção automática de PE, poly-G).
process FASTQC_RAW {
    tag "$id"
    label 'process_low'
    conda "${projectDir}/envs/ngs.yml"
    publishDir "${params.outdir}/01_qc/fastqc_raw", mode: 'copy'

    input:
    tuple val(id), path(reads)

    output:
    path "*_fastqc.zip",  emit: zip
    path "*_fastqc.html", emit: html

    script:
    """
    fastqc --threads ${task.cpus} ${reads[0]} ${reads[1]}
    """
}

process FASTP {
    tag "$id"
    label 'process_low'
    conda "${projectDir}/envs/ngs.yml"
    publishDir "${params.outdir}/01_qc/fastp", mode: 'copy', pattern: "*.{json,html}"

    input:
    tuple val(id), path(reads)

    output:
    tuple val(id), path("${id}_1.trimmed.fastq.gz"), path("${id}_2.trimmed.fastq.gz"), emit: reads
    path "${id}.fastp.json", emit: json
    path "${id}.fastp.html", emit: html

    script:
    """
    fastp \\
        -i ${reads[0]} -I ${reads[1]} \\
        -o ${id}_1.trimmed.fastq.gz -O ${id}_2.trimmed.fastq.gz \\
        --detect_adapter_for_pe --trim_poly_g \\
        --qualified_quality_phred ${params.fastp_qual} --length_required ${params.fastp_min_length} \\
        --thread ${task.cpus} \\
        --json ${id}.fastp.json --html ${id}.fastp.html --report_title ${id}
    """
}
