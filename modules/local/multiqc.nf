process MULTIQC {
    label 'process_low'
    conda "${projectDir}/envs/ngs.yml"
    publishDir "${params.outdir}/01_qc", mode: 'copy'

    input:
    path files
    path config

    output:
    path "multiqc_report.html", emit: html
    path "multiqc_report_data", emit: data

    script:
    """
    multiqc . --config ${config} --filename multiqc_report.html --force
    """
}
