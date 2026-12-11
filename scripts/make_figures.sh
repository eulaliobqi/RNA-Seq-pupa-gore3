#!/usr/bin/env bash
# Gera tabelas + figuras de uma etapa e copia figuras já produzidas pelo pipeline.
# Uso (no servidor): micromamba run -n pupa-r bash scripts/make_figures.sh {qc|align|quant|de}  -> ~/rna-seq-pupa/figuras/ (copiar depois para figuras/ do repo)
set -euo pipefail
S=$1; R=${2:-$HOME/rna-seq-pupa/results}; H=$(cd "$(dirname "$0")/.." && pwd); F=${3:-$HOME/rna-seq-pupa/figuras}
case $S in qc) D=01_qc;; align) D=02_alinhamento;; quant) D=03_quantificacao;; de) D=04_de;; esac
mkdir -p "$F/$D/tabelas"
if [ "$S" != de ]; then
  python3 "$H/scripts/stage_tables.py" "$S" "$R" "$F/$D/tabelas" "$H/assets/samplesheet.tsv"
  Rscript "$H/scripts/stage_figures.R" "$S" "$F/$D/tabelas" "$F/$D"
fi
[ "$S" = quant ] && cp -f "$R"/05_qc_amostra/*.{png,pdf} "$F/$D/" 2>/dev/null || true
[ "$S" = de ] && cp -f "$R"/08_figuras/*.{png,pdf} "$F/$D/" 2>/dev/null || true
[ "$S" = qc ] && cp -f "$R/01_qc/multiqc_report.html" "$F/$D/" 2>/dev/null || true
ls "$F/$D"
