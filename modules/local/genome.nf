// Genoma: GFF3 -> GTF (gffread), correção de gene_id, índice STAR, índice Salmon
// decoy-aware com --keepDuplicates, tx2gene. Cada processo é pulado (when:) se o
// artefato correspondente foi fornecido por parâmetro (ver conf/reuse_larva.config).
process GFFREAD_TO_GTF {
    label 'process_low'
    conda "${projectDir}/envs/ngs.yml"

    input:
    path genome_gff

    output:
    path "genoma.gtf", emit: gtf

    when:
    !params.gtf_fixed

    script:
    """
    gffread ${genome_gff} -T -o genoma.gtf
    """
}

process FIX_GTF_GENEID {
    label 'process_low'
    publishDir "${params.outdir}/02_genome", mode: 'copy'

    input:
    path gtf_raw

    output:
    path "genoma.fixed.gtf", emit: gtf

    when:
    !params.gtf_fixed

    script:
    """
    awk -f ${projectDir}/bin/fix_gtf_geneid.awk ${gtf_raw} > genoma.fixed.gtf
    n=\$(grep -vc 'gene_id' genoma.fixed.gtf || true)
    echo "Linhas sem gene_id (deve ser 0): \$n"
    [ "\$n" -eq 0 ]
    """
}

process STAR_INDEX {
    label 'process_high'
    conda "${projectDir}/envs/ngs.yml"
    publishDir "${params.outdir}/02_genome", mode: 'copy'

    input:
    path genome_fasta
    path gtf

    output:
    path "star_index", emit: index

    when:
    !params.star_index

    script:
    // sjdbOverhang = 151 - 1; genomeSAindexNbases = min(14, log2(397 Mb)/2 - 1) = 13
    """
    mkdir star_index
    STAR --runMode genomeGenerate --runThreadN ${task.cpus} --genomeDir star_index \\
        --genomeFastaFiles ${genome_fasta} --sjdbGTFfile ${gtf} \\
        --sjdbOverhang 150 --genomeSAindexNbases 13
    """
}

process SALMON_INDEX {
    label 'process_high'
    conda "${projectDir}/envs/salmon.yml"
    publishDir "${params.outdir}/02_genome", mode: 'copy'

    input:
    path genome_fasta
    path gtf

    output:
    path "salmon_index", emit: index

    when:
    !params.salmon_index

    script:
    """
    gffread -w transcripts.fa -g ${genome_fasta} ${gtf}
    grep '^>' ${genome_fasta} | sed 's/^>//; s/ .*//' > decoys.txt
    cat transcripts.fa ${genome_fasta} > gentrome.fa
    salmon index --threads ${task.cpus} --transcripts gentrome.fa --decoys decoys.txt \\
        --index salmon_index --keepDuplicates -k 31
    """
}

process BUILD_TX2GENE {
    label 'process_low'
    publishDir "${params.outdir}/02_genome", mode: 'copy'

    input:
    path gtf

    output:
    path "tx2gene.tsv", emit: tx2gene
    path "tx2gene_summary.csv", emit: summary

    when:
    !params.tx2gene

    script:
    """
    python3 ${projectDir}/bin/build_tx2gene.py ${gtf} tx2gene.tsv tx2gene_summary.csv
    """
}
