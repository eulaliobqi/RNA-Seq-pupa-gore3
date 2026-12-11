#!/usr/bin/env nextflow
// ============================================================
// RNA-Seq-pupa-gore3 — pipeline de transcriptoma (pupas, A. gemmatalis)
//
//   samplesheet -> validação -> FastQC -> fastp -> STAR (2-pass)
//   -> strandedness (empírica) -> featureCounts + Salmon (decoy-aware)
//   -> tximport -> QC de amostra -> DESeq2 (+edgeR) -> goseq/fgsea -> figuras
//
// Uso (no servidor, dentro de `screen -S pupa`):
//   nextflow run main.nf -profile debian,reuse_larva --until qc     -resume
//   nextflow run main.nf -profile debian,reuse_larva --until quant  -resume
//   nextflow run main.nf -profile debian,reuse_larva --until all    -resume
// ============================================================

nextflow.enable.dsl = 2

include { VALIDATE_SAMPLESHEET } from './modules/local/preflight'
include { FASTQC_RAW; FASTP } from './modules/local/qc_trim'
include { GFFREAD_TO_GTF; FIX_GTF_GENEID; STAR_INDEX; SALMON_INDEX; BUILD_TX2GENE } from './modules/local/genome'
include { STAR_ALIGN; STRAND_TEST; DECIDE_STRAND; FEATURECOUNTS } from './modules/local/align'
include { SALMON_QUANT; TXIMPORT; QC_AMOSTRA } from './modules/local/quant'
include { DESEQ2; EDGER_CHECK; GOSEQ; FGSEA; FIGURES } from './modules/local/de'
include { MULTIQC } from './modules/local/multiqc'

workflow {
    def stages = ['qc', 'align', 'quant', 'de', 'all']
    def level  = stages.indexOf(params.until)
    if (level < 0) {
        error "--until deve ser um de: ${stages.join(', ')}"
    }

    log.info """
    RNA-Seq-pupa-gore3 v${workflow.manifest.version}
    until       : ${params.until}
    samplesheet : ${params.samplesheet}
    contrastes  : ${params.contrasts}
    outdir      : ${params.outdir}
    """.stripIndent()

    // ── 0. Pré-voo ───────────────────────────────────────────
    VALIDATE_SAMPLESHEET(file(params.samplesheet), file(params.contrasts), params.until)
    def ss_valid = VALIDATE_SAMPLESHEET.out.valid.first()

    def reads = ss_valid
        .splitCsv(header: true, sep: '\t')
        .map { row -> tuple(row.sample, [file(row.fastq_1), file(row.fastq_2)]) }

    // ── 1. QC + trimagem ─────────────────────────────────────
    FASTQC_RAW(reads)
    FASTP(reads)
    def mqc = FASTQC_RAW.out.zip.mix(FASTP.out.json)

    if (level >= 1) {
        // ── 2. Genoma (construído ou reaproveitado) ──────────
        GFFREAD_TO_GTF(file(params.genome_gff))
        FIX_GTF_GENEID(GFFREAD_TO_GTF.out.gtf)
        def gtf_pre = params.gtf_fixed ? channel.fromPath(params.gtf_fixed) : channel.empty()
        def gtf     = FIX_GTF_GENEID.out.gtf.mix(gtf_pre).first()

        STAR_INDEX(file(params.genome_fasta), gtf)
        def star_pre = params.star_index ? channel.fromPath(params.star_index, type: 'dir') : channel.empty()
        def star_idx = STAR_INDEX.out.index.mix(star_pre).first()

        // ── 3. Alinhamento + strandedness ────────────────────
        STAR_ALIGN(FASTP.out.reads, star_idx)
        STRAND_TEST(STAR_ALIGN.out.bam, gtf)
        DECIDE_STRAND(STRAND_TEST.out.summary.collect())

        def manual_code = params.strandedness.toString() == 'auto' ? channel.empty() : channel.value(params.strandedness.toString())
        def strand_code = DECIDE_STRAND.out.code.map { f -> f.text.trim() }.mix(manual_code).first()
        def libtype     = strand_code.map { c -> c == '2' ? 'ISR' : (c == '1' ? 'ISF' : 'IU') }

        mqc = mqc.mix(STAR_ALIGN.out.log)

        if (level >= 2) {
            // ── 4. Quantificação ─────────────────────────────
            FEATURECOUNTS(STAR_ALIGN.out.bam.map { id, bam -> bam }.collect(), gtf, strand_code)

            SALMON_INDEX(file(params.genome_fasta), gtf)
            def salmon_pre = params.salmon_index ? channel.fromPath(params.salmon_index, type: 'dir') : channel.empty()
            def salmon_idx = SALMON_INDEX.out.index.mix(salmon_pre).first()

            SALMON_QUANT(FASTP.out.reads, salmon_idx, libtype)

            BUILD_TX2GENE(gtf)
            def tx_pre = params.tx2gene ? channel.fromPath(params.tx2gene) : channel.empty()
            def tx2gene = BUILD_TX2GENE.out.tx2gene.mix(tx_pre).first()

            TXIMPORT(SALMON_QUANT.out.quant.collect(), tx2gene, ss_valid)
            QC_AMOSTRA(TXIMPORT.out.dds)

            mqc = mqc.mix(FEATURECOUNTS.out.summary, SALMON_QUANT.out.quant)

            if (level >= 3) {
                // ── 5. Expressão diferencial ─────────────────
                DESEQ2(TXIMPORT.out.dds, file(params.contrasts))
                def de_files = DESEQ2.out.everything.flatten().collect()
                EDGER_CHECK(TXIMPORT.out.txi_ls, ss_valid, file(params.contrasts), de_files)

                if (level >= 4) {
                    // ── 6. Enriquecimento + figuras ──────────
                    FIGURES(de_files, ss_valid)
                    if (file(params.gene_to_go_curado).exists() && file(params.gene_lengths).exists()) {
                        GOSEQ(de_files, file(params.gene_lengths), file(params.gene_to_go_curado))
                        FGSEA(de_files, file(params.gene_to_go_curado))
                    }
                    else {
                        log.warn "Anotação GO não encontrada (gene_to_go_curado / gene_lengths): enriquecimento pulado."
                    }
                }
            }
        }
    }

    // ── MultiQC final ────────────────────────────────────────
    MULTIQC(mqc.collect(), file("${projectDir}/assets/multiqc_config.yaml"))
}
