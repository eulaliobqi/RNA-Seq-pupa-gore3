#!/usr/bin/env bash
# Orquestracao noturna (12-13/12/2026): espera a etapa 4 (DE), dispara a etapa 5 e as camadas opcionais
# em duas pistas, roda a sensibilidade por replica e consolida. Nada aqui altera dados ja gerados.
REPO=$HOME/RNA-Seq-pupa-gore3; RES=$HOME/rna-seq-pupa/results; LOG=$HOME/rna-seq-pupa/logs
export PATH=$HOME/miniforge3/bin:$HOME/miniforge3/envs/nf-core-env/bin:$PATH
st() { echo "[$(date '+%F %T')] $*" | tee -a $LOG/noite_status.log; }
st "aguardando fim da etapa 4 (screen pupa_de)"
while screen -ls | grep -q "\.pupa_de"; do sleep 60; done
if [ ! -s $RES/06_de/deseq2/resumo_deseq2.csv ]; then
  st "DE nao produziu resumo_deseq2.csv; tentando novo -resume (1x)"
  ( cd $REPO && nextflow run main.nf -profile debian,reuse_larva --until de -resume > $LOG/etapa4_de_retry.log 2>&1 )
fi
[ -s $RES/06_de/deseq2/resumo_deseq2.csv ] || { st "ABORTADO: DE ausente apos retry"; exit 1; }
st "DE ok: $(tr '\n' ';' < $RES/06_de/deseq2/resumo_deseq2.csv)"
cd $REPO
# pista A: etapa 5 (goseq/fgsea/figuras) -> TF -> WGCNA
( st "A: etapa 5"; nextflow run main.nf -profile debian,reuse_larva --until all -resume > $LOG/etapa5_all.log 2>&1 && st "A: etapa 5 ok" || st "A: etapa 5 FALHOU (ver etapa5_all.log)"
  for l in tf wgcna; do st "A: $l"; bash scripts/run_extras.sh $l > $LOG/extras_$l.log 2>&1 && st "A: $l ok" || st "A: $l FALHOU (ver extras_$l.log)"; done ) &
# pista B: lncRNA -> splicing
( for l in lncrna splicing; do st "B: $l"; bash scripts/run_extras.sh $l > $LOG/extras_$l.log 2>&1 && st "B: $l ok" || st "B: $l FALHOU (ver extras_$l.log)"; done ) &
# pista C: sensibilidade por replica
( st "C: sensibilidade"; mkdir -p $RES/09_extras/sensibilidade
  $HOME/miniforge3/envs/r-analysis/bin/Rscript bin/extras/sensibilidade_de.R --dds_rds $RES/04_quant/tximport/dds_raw.rds --contrasts assets/contrasts.tsv --outdir $RES/09_extras/sensibilidade > $LOG/extras_sensibilidade.log 2>&1 && st "C: sensibilidade ok" || st "C: sensibilidade FALHOU" ) &
wait
st "todas as pistas terminaram; consolidando"
python3 scripts/consolidar_noite.py > $LOG/consolidar.log 2>&1 && st "consolidado: $RES/RESUMO_NOITE.md" || st "consolidacao FALHOU"
