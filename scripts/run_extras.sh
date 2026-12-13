#!/usr/bin/env bash
# Camadas opcionais da pupa (fora do main.nf): tf | lncrna | wgcna | splicing
# Uso (no servidor, dentro de `screen -S pupa_<camada>`):  bash scripts/run_extras.sh <camada>
# Pre-requisito: etapa 4 (DE) concluida (results/06_de/deseq2) e BAMs em results/03_align/star.
# Portado do projeto da lagarta (nova-analise): mesmos ambientes, parametros e criterios.
set -euo pipefail
LAYER=${1:?uso: run_extras.sh tf|lncrna|wgcna|splicing}
REPO=${REPO:-$HOME/RNA-Seq-pupa-gore3}
RES=${RES:-$HOME/rna-seq-pupa/results}
OUT=$RES/09_extras/$LAYER
GFF=$OUT/genoma_com_genes.gff3   # gerado do GTF com gffread (o genomic.gff original nao existe mais)
E=$HOME/miniforge3/envs
GTF=$HOME/nova-analise-GORE3/results/P2_genoma_indices/genoma.fixed.gtf
FASTA=$HOME/rnaseq-Anticarsia-GORE3/genome_annotation/genoma.fa
DE=$RES/06_de/deseq2
SS=$REPO/assets/samplesheet.tsv
CT=$REPO/assets/contrasts.tsv
THREADS=${THREADS:-12}
PY=$E/pydeseq2-env/bin/python3
RS=$E/r-analysis/bin/Rscript
mkdir -p "$OUT"
cd "$OUT"
echo "[$(date '+%F %T')] camada=$LAYER saida=$OUT"
[ -s "$DE/resumo_deseq2.csv" ] || { echo "DE nao encontrada em $DE"; exit 1; }

grupo_ids() { awk -F'\t' -v g="$1" 'NR>1 && $4==g && $6==1 {print $1}' "$SS"; }

case "$LAYER" in
tf)
  $RS "$REPO/bin/extras/get_go_tf_descendants.R" go_tf_descendants.txt
  $PY "$REPO/bin/extras/make_sets.py" --deseq2_dir "$DE" --contrasts "$CT" --outdir sets
  $PY "$REPO/bin/extras/classify_tfs.py" \
    --go_tf_descendants go_tf_descendants.txt \
    --pfam2go "$HOME/nova-analise-GORE3/dados_externos/pfam2go" \
    --interpro2go "$HOME/nova-analise-GORE3/dados_externos/interpro2go" \
    --gene_to_protein "$HOME/rnaseq-Anticarsia-GORE3/resultados_server/fase7_blocoB/gene_to_representative_protein.tsv" \
    --interproscan_tsv "$HOME/rnaseq-Anticarsia-GORE3/resultados_server/fase7_blocoD/protein_representative.faa.tsv" \
    --sets_dir sets --counts_csv "$DE/counts_normalized.csv" --outdir . \
    --contrasts $(awk -F'\t' 'NR>1{print $1}' "$CT")
  ;;
wgcna)
  $RS "$REPO/bin/extras/run_wgcna.R" --dds_rds "$RES/04_quant/tximport/dds_raw.rds" --outdir . --threads "$THREADS"
  $RS "$REPO/bin/extras/run_wgcna_module_go.R" wgcna_modules.csv module_trait_padj.csv \
    "$HOME/nova-analise-GORE3/results/P7_enriquecimento/anotacao/gene_to_go_curado.csv" module_go
  ;;
lncrna)
  ST=$E/rnaseq-tools/bin/stringtie; GC=$E/rnaseq-tools/bin/gffcompare; GR=$E/ngs/bin/gffread
  mkdir -p individual quant
  for bam in "$RES"/03_align/star/*.bam; do
    id=$(basename "$bam" .bam)
    [ -s "individual/$id.gtf" ] || $ST "$bam" -G "$GTF" --rf -p "$THREADS" -o "individual/$id.gtf"
  done
  ls individual/*.gtf > lista_gtfs.txt
  $ST --merge -G "$GTF" -p "$THREADS" -o merged.gtf lista_gtfs.txt
  $GC -r "$GTF" -o gffcmp merged.gtf
  awk -F'\t' 'NR>1 && ($3=="u" || $3=="x") {print $5}' gffcmp.merged.gtf.tmap | sort -u > ids_ux.txt
  $GR merged.gtf -g "$FASTA" -w todos_montados.fa
  $PY - <<'PYEOF'
alvo = {l.strip() for l in open("ids_ux.txt") if l.strip()}
seqs, nome, buf = {}, None, []
for linha in open("todos_montados.fa"):
    if linha.startswith(">"):
        if nome: seqs[nome] = "".join(buf)
        nome, buf = linha[1:].split()[0], []
    else:
        buf.append(linha.strip())
if nome: seqs[nome] = "".join(buf)
longos = {k: v for k, v in seqs.items() if k in alvo and len(v) >= 200}
with open("candidatos_200nt.fa", "w") as o:
    for k, v in longos.items():
        o.write(f">{k}\n")
        for i in range(0, len(v), 60): o.write(v[i:i+60] + "\n")
print(f"candidatos u/x >=200nt: {len(longos)}/{len(alvo)}")
PYEOF
  $E/cpc2/bin/python $E/cpc2/bin/CPC2.py -i candidatos_200nt.fa -o cpc2 --ORF
  $PY "$REPO/bin/extras/build_lncrna_final.py" --tmap gffcmp.merged.gtf.tmap --cpc2_out cpc2.txt --out_csv lncrna_final.csv --out_ids lncrna_ids.txt
  : > lista_amostras.txt
  for bam in "$RES"/03_align/star/*.bam; do
    id=$(basename "$bam" .bam); mkdir -p quant/$id
    [ -s "quant/$id/$id.gtf" ] || $ST "$bam" -e -B -G merged.gtf --rf -p "$THREADS" -o quant/$id/$id.gtf
    printf '%s\t%s\n' "$id" "$PWD/quant/$id/$id.gtf" >> lista_amostras.txt
  done
  $PY "$REPO/bin/extras/prepDE.py" -i lista_amostras.txt -g gene_count_matrix.csv -t transcript_count_matrix.csv
  $RS "$REPO/bin/extras/run_deseq2_lncrna.R" --counts_matrix transcript_count_matrix.csv --lncrna_ids lncrna_ids.txt \
    --samplesheet "$SS" --contrasts "$CT" --outdir lncrna_de
  ;;
splicing)
  RM="$E/rnaseq-tools/bin/python $E/rnaseq-tools/rMATS/rmats.py"
  mkdir -p rmats majiq
  [ -s "$GFF" ] || { $E/rnaseq-tools/bin/gffread "$GTF" -o genoma_do_gtf.gff3 && $PY "$REPO/bin/extras/gff_add_genes.py" genoma_do_gtf.gff3 "$GFF"; }
  # --- rMATS: um por contraste (BAMs STAR 2-pass; ver nota no artigo) ---
  tail -n +2 "$CT" | while IFS=$'\t' read -r cid tr rf; do
    [ -s "rmats/$cid/out/SE.MATS.JC.txt" ] && continue
    mkdir -p "rmats/$cid/out" "rmats/$cid/tmp"
    grupo_ids "$tr" | sed "s#.*#$RES/03_align/star/&.bam#" | paste -sd, > "rmats/$cid/b1.txt"
    grupo_ids "$rf" | sed "s#.*#$RES/03_align/star/&.bam#" | paste -sd, > "rmats/$cid/b2.txt"
    $RM --b1 "rmats/$cid/b1.txt" --b2 "rmats/$cid/b2.txt" --gtf "$GTF" --od "rmats/$cid/out" --tmp "rmats/$cid/tmp" \
      -t paired --readLength 151 --variable-read-length --libType fr-firststrand --nthread "$THREADS"
  done
  # --- MAJIQ ---
  LIC=$HOME/majiq_license_academic_official.lic
  source "$HOME/miniforge3/etc/profile.d/conda.sh"; conda activate majiq-env
  { printf 'path\tgroup\n'; awk -F'\t' -v r="$RES" 'NR>1 && $6==1 {printf "%s/03_align/star/%s.bam\t%s\n", r, $1, $4}' "$SS"; } > majiq/experiments.tsv
  [ -d majiq/build ] || majiq build "$GFF" majiq/experiments.tsv majiq/build --strandness REVERSE --nthreads "$THREADS" --license "$LIC" --overwrite
  ids=$(awk -F'\t' 'NR>1 && $6==1 {print $1}' "$SS" | paste -sd' ')
  sjs=$(for i in $ids; do printf 'majiq/build/%s.sj ' "$i"; done)
  [ -d majiq/psi_coverage.zarr ] || majiq psi-coverage majiq/build/splicegraph.zarr majiq/psi_coverage.zarr $sjs --prefixes $ids --nthreads "$THREADS" --license "$LIC" --overwrite
  tail -n +2 "$CT" | while IFS=$'\t' read -r cid tr rf; do
    [ -s "majiq/$cid.deltapsi.tsv" ] && continue
    majiq deltapsi -psi1 majiq/psi_coverage.zarr --select-grp1-prefixes $(grupo_ids "$tr" | paste -sd' ') \
      -psi2 majiq/psi_coverage.zarr --select-grp2-prefixes $(grupo_ids "$rf" | paste -sd' ') \
      -n "$tr" "$rf" --splicegraph majiq/build/splicegraph.zarr --nthreads "$THREADS" --license "$LIC" --overwrite \
      --output-tsv "majiq/$cid.deltapsi.tsv" --output-voila "majiq/$cid.voila.zarr"
  done
  conda deactivate
  # --- cruzamento com a DE (universo = genes testados na DE) ---
  mkdir -p cross_reference
  tail -n +2 "$CT" | while IFS=$'\t' read -r cid tr rf; do
    n=$(( $(wc -l < "$DE/deseq2_${cid}_all.csv") - 1 ))
    $PY "$REPO/bin/extras/cross_reference_splicing_de.py" --contraste "$cid" --rmats_dir "rmats/$cid/out" \
      --majiq_tsv "majiq/$cid.deltapsi.tsv" --de_up_csv "$DE/deseq2_${cid}_up.csv" --de_down_csv "$DE/deseq2_${cid}_down.csv" \
      --universo_n "$n" --out_csv "cross_reference/${cid}_cross_reference.csv"
  done
  ;;
*) echo "camada desconhecida: $LAYER"; exit 2;;
esac
echo "[$(date '+%F %T')] camada=$LAYER concluida"
