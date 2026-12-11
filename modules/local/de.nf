// Expressão diferencial (DESeq2 + checagem edgeR), enriquecimento (goseq, fgsea), figuras.
process DESEQ2 {
    label 'process_medium'
    conda "${projectDir}/envs/r-analysis.yml"
    publishDir "${params.outdir}/06_de/deseq2", mode: 'copy'

    input:
    path dds
    path contrasts

    output:
    path "{deseq2_*.csv,resumo_deseq2.csv,vst_model.csv,counts_normalized.csv,dds_fit.rds,sessionInfo_deseq2.txt}", emit: everything

    script:
    def use_batch = params.batch_column ? 'true' : 'false'
    """
    Rscript ${projectDir}/bin/run_deseq2.R --dds_rds ${dds} --contrasts ${contrasts} --outdir . \\
        --padj ${params.padj_cutoff} --lfc ${params.lfc_cutoff} --min_count ${params.min_count} \\
        --use_batch ${use_batch}
    """
}

process EDGER_CHECK {
    label 'process_low'
    conda "${projectDir}/envs/r-analysis.yml"
    publishDir "${params.outdir}/06_de/edger_check", mode: 'copy'

    input:
    path txi
    path samplesheet
    path contrasts
    path deseq2_files

    output:
    path "{edger_*.csv,concordancia_deseq2_edger.csv}", emit: all

    when:
    params.run_edger_check

    script:
    def use_batch = params.batch_column ? 'true' : 'false'
    """
    Rscript ${projectDir}/bin/run_edger_check.R --txi_rds ${txi} --samplesheet ${samplesheet} \\
        --contrasts ${contrasts} --deseq2_dir . --outdir . \\
        --padj ${params.padj_cutoff} --lfc ${params.lfc_cutoff} --use_batch ${use_batch}
    """
}

process GOSEQ {
    label 'process_low'
    conda "${projectDir}/envs/r-analysis.yml"
    publishDir "${params.outdir}/07_enriquecimento/goseq", mode: 'copy'

    input:
    path deseq2_files
    path lengths
    path g2go

    output:
    path "{goseq_*.csv,resumo_goseq.csv}", emit: all

    script:
    """
    Rscript ${projectDir}/bin/run_goseq.R --deseq2_dir . --lengths ${lengths} --g2go ${g2go} --outdir out \\
        --min_size ${params.go_min_size} --max_size ${params.go_max_size}
    mv out/* . && rmdir out
    """
}

process FGSEA {
    label 'process_low'
    conda "${projectDir}/envs/r-analysis.yml"
    publishDir "${params.outdir}/07_enriquecimento/fgsea", mode: 'copy'

    input:
    path deseq2_files
    path g2go

    output:
    path "{fgsea_*.csv,resumo_fgsea.csv}", emit: all

    script:
    """
    Rscript ${projectDir}/bin/run_fgsea.R --deseq2_dir . --g2go ${g2go} --outdir out \\
        --min_size ${params.go_min_size} --max_size ${params.go_max_size}
    mv out/* . && rmdir out
    """
}

process FIGURES {
    label 'process_low'
    conda "${projectDir}/envs/r-analysis.yml"
    publishDir "${params.outdir}/08_figuras", mode: 'copy'

    input:
    path deseq2_files
    path samplesheet

    output:
    path "*.{png,pdf}", emit: all

    script:
    """
    Rscript ${projectDir}/bin/plot_figures.R --deseq2_dir . --samplesheet ${samplesheet} --outdir . \\
        --padj ${params.padj_cutoff} --lfc ${params.lfc_cutoff}
    """
}
