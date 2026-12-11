// Salmon (decoy-aware, selective alignment) -> tximport -> dds; QC de amostra.
process SALMON_QUANT {
    tag "$id"
    label 'process_medium'
    conda "${projectDir}/envs/salmon.yml"
    publishDir "${params.outdir}/04_quant/salmon", mode: 'copy'

    input:
    tuple val(id), path(r1), path(r2)
    path salmon_index
    val libtype

    output:
    path "${id}", emit: quant

    script:
    """
    salmon quant --index ${salmon_index} --libType ${libtype} -1 ${r1} -2 ${r2} \\
        --threads ${task.cpus} --validateMappings --gcBias --seqBias --output ${id}
    """
}

process TXIMPORT {
    label 'process_medium'
    conda "${projectDir}/envs/r-analysis.yml"
    publishDir "${params.outdir}/04_quant/tximport", mode: 'copy'

    input:
    path quant_dirs
    path tx2gene
    path samplesheet

    output:
    path "dds_raw.rds", emit: dds
    path "txi_lengthscaled.rds", emit: txi_ls
    path "gene_*.csv", emit: matrices

    script:
    """
    mkdir salmon_all
    for d in ${quant_dirs}; do ln -s \$(readlink -f \$d) salmon_all/\$(basename \$d); done
    Rscript ${projectDir}/bin/build_dds_tximport.R --salmon_dir salmon_all --tx2gene ${tx2gene} \\
        --samplesheet ${samplesheet} --outdir .
    """
}

process QC_AMOSTRA {
    label 'process_medium'
    conda "${projectDir}/envs/r-analysis.yml"
    publishDir "${params.outdir}/05_qc_amostra", mode: 'copy'

    input:
    path dds

    output:
    path "*.{png,pdf,csv,txt}", emit: all

    script:
    """
    Rscript ${projectDir}/bin/qc_amostra.R --dds_rds ${dds} --outdir .
    """
}
