// Validação da samplesheet/contrastes antes de qualquer computação cara.
process VALIDATE_SAMPLESHEET {
    label 'process_low'
    publishDir "${params.outdir}/00_preflight", mode: 'copy'

    input:
    path samplesheet
    path contrasts
    val until

    output:
    path "samplesheet.valid.tsv", emit: valid
    path "samplesheet_report.txt", emit: report

    script:
    """
    python3 ${projectDir}/bin/validate_samplesheet.py \\
        --samplesheet ${samplesheet} --contrasts ${contrasts} --until ${until} \\
        --out samplesheet.valid.tsv --report samplesheet_report.txt
    """
}
