// Alinhamento STAR 2-pass + decisão empírica de strandedness + featureCounts.
process STAR_ALIGN {
    tag "$id"
    label 'process_medium'
    conda "${projectDir}/envs/ngs.yml"
    publishDir "${params.outdir}/03_align/star", mode: 'copy', pattern: "*.{bam,bai,final.out}"

    input:
    tuple val(id), path(r1), path(r2)
    path star_index

    output:
    tuple val(id), path("${id}.bam"), emit: bam
    path "${id}.bam.bai", emit: bai
    path "${id}.Log.final.out", emit: log

    script:
    """
    STAR --runMode alignReads --runThreadN ${task.cpus} --genomeDir ${star_index} \\
        --readFilesIn ${r1} ${r2} --readFilesCommand zcat \\
        --outSAMtype BAM SortedByCoordinate --twopassMode Basic \\
        --limitBAMsortRAM 30000000000 --outFileNamePrefix ${id}.
    mv ${id}.Aligned.sortedByCoord.out.bam ${id}.bam
    samtools index -@ ${task.cpus} ${id}.bam
    """
}

process STRAND_TEST {
    tag "$id"
    label 'process_low'
    conda "${projectDir}/envs/ngs.yml"

    input:
    tuple val(id), path(bam)
    path gtf

    output:
    path "${id}_s*.txt.summary", emit: summary

    when:
    params.strandedness.toString() == 'auto'

    script:
    """
    for s in 0 1 2; do
        featureCounts -T ${task.cpus} -p --countReadPairs -s \$s -a ${gtf} -g gene_id -t exon \\
            -o ${id}_s\${s}.txt ${bam}
    done
    """
}

process DECIDE_STRAND {
    label 'process_low'
    publishDir "${params.outdir}/03_align", mode: 'copy'

    input:
    path summaries

    output:
    path "strandedness.csv", emit: csv
    path "strand_code.txt", emit: code
    path "salmon_libtype.txt", emit: libtype

    when:
    params.strandedness.toString() == 'auto'

    script:
    """
    python3 ${projectDir}/bin/decide_strandedness.py --allow-mixed ${params.allow_mixed_strandedness} ${summaries}
    """
}

process FEATURECOUNTS {
    label 'process_medium'
    conda "${projectDir}/envs/ngs.yml"
    publishDir "${params.outdir}/04_quant/featurecounts", mode: 'copy'

    input:
    path bams
    path gtf
    val strand

    output:
    path "gene_counts.txt", emit: counts
    path "gene_counts.txt.summary", emit: summary

    script:
    """
    featureCounts -T ${task.cpus} -p --countReadPairs -s ${strand} \\
        -a ${gtf} -g gene_id -t exon -o gene_counts.txt ${bams}
    """
}
