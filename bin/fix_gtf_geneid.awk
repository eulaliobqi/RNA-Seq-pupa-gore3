# Insere gene_id (= mesmo valor de transcript_id) em linhas do GTF que têm
# transcript_id mas não têm gene_id — defeito real da conversão gffread
# GFF3->GTF para genes "LOC" não-caracterizados sem mRNA intermediário no
# GFF3 da RefSeq (gene->exon direto, sem hierarquia gene->mRNA->exon).
# Adaptado de fase3_blocoA/fix_gtf_missing_geneid.sh do projeto antigo.
/gene_id/ { print; next }
{
  if (match($0, /transcript_id "[^"]+"/)) {
    tid_full = substr($0, RSTART, RLENGTH)
    split(tid_full, a, "\"")
    tid_val = a[2]
    sub(/transcript_id "[^"]+";/, "transcript_id \"" tid_val "\"; gene_id \"" tid_val "\";")
  }
  print
}
