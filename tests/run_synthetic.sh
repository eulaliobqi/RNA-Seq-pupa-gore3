#!/usr/bin/env bash
# Teste de fumaça dos scripts R (sem Nextflow). Requer o env `pupa-r`.
#   micromamba run -n pupa-r bash tests/run_synthetic.sh /tmp/pupa_synth
set -euo pipefail
T=${1:-/tmp/pupa_synth}; H=$(cd "$(dirname "$0")/.." && pwd); B=$H/bin
rm -rf "$T"; Rscript "$H/tests/make_synthetic.R" "$T"
Rscript $B/build_dds_tximport.R --salmon_dir $T/salmon --tx2gene $T/tx2gene.tsv --samplesheet $T/samplesheet.tsv --outdir $T/tximport
Rscript $B/qc_amostra.R --dds_rds $T/tximport/dds_raw.rds --outdir $T/qc
Rscript $B/run_deseq2.R --dds_rds $T/tximport/dds_raw.rds --contrasts $T/contrasts.tsv --outdir $T/deseq2
Rscript $B/run_edger_check.R --txi_rds $T/tximport/txi_lengthscaled.rds --samplesheet $T/samplesheet.tsv \
    --contrasts $T/contrasts.tsv --deseq2_dir $T/deseq2 --outdir $T/edger
Rscript $B/run_goseq.R --deseq2_dir $T/deseq2 --lengths $T/gene_lengths.tsv --g2go $T/gene_to_go.csv --outdir $T/goseq --min_size 5
Rscript $B/run_fgsea.R --deseq2_dir $T/deseq2 --g2go $T/gene_to_go.csv --outdir $T/fgsea --min_size 5
Rscript $B/plot_figures.R --deseq2_dir $T/deseq2 --samplesheet $T/samplesheet.tsv --outdir $T/fig
echo "SINTÉTICO OK"; ls $T/fig | head
