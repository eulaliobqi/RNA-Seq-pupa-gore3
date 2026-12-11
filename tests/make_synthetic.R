#!/usr/bin/env Rscript
# Gera um conjunto sintético (12 amostras, 4 grupos x 3, 2 lotes, 3000 genes, 1 transcrito/gene)
# em formato Salmon, para testar os scripts R sem dados reais.
set.seed(42)
out <- commandArgs(TRUE)[1]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
G <- 3000; genes <- sprintf("gene-%04d", 1:G); tx <- sprintf("rna-%04d", 1:G)
len <- round(runif(G, 500, 4000)); base <- rgamma(G, 1, 0.01) + 5
grp <- rep(c("Control", "Benzamidine", "SKTI", "GORE3"), each = 3)
lote <- c("A","A","B", "A","B","B", "A","A","B", "A","B","B")
fc <- matrix(1, G, 4); colnames(fc) <- c("Control","Benzamidine","SKTI","GORE3")
de <- sample(G, 300); fc[de[1:150], "GORE3"] <- 4; fc[de[151:300], "GORE3"] <- 0.25
fc[de[1:60], "SKTI"] <- 3
ss <- data.frame(sample = sprintf("S%02d", 1:12), fastq_1 = "x", fastq_2 = "y",
                 condition = grp, lote = paste0("run", lote), include = 1)
for (i in 1:12) {
  mu <- base * fc[, grp[i]] * ifelse(lote[i] == "B", 1.1, 1)
  n <- rnbinom(G, mu = mu, size = 10)
  d <- file.path(out, "salmon", ss$sample[i]); dir.create(d, recursive = TRUE, showWarnings = FALSE)
  tpm <- n / len; tpm <- tpm / sum(tpm) * 1e6
  write.table(data.frame(Name = tx, Length = len, EffectiveLength = len - 100, TPM = tpm, NumReads = n),
              file.path(d, "quant.sf"), sep = "\t", quote = FALSE, row.names = FALSE)
}
write.table(ss, file.path(out, "samplesheet.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(tx, genes), file.path(out, "tx2gene.tsv"), sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
write.table(data.frame(contrast_id = c("Benzamidine_vs_Control", "SKTI_vs_Control", "GORE3_vs_Control", "GORE3_vs_SKTI"),
  group_test = c("Benzamidine", "SKTI", "GORE3", "GORE3"), group_ref = c("Control", "Control", "Control", "SKTI")),
  file.path(out, "contrasts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
# anotação GO sintética: 40 termos de 30 genes; os 2 primeiros enriquecidos em genes 'up' de GORE3
g2go <- do.call(rbind, lapply(1:40, function(k) data.frame(gene_id = if (k <= 2) genes[de[((k-1)*40+1):(k*40)]] else sample(genes, 30),
                                                           go_id = sprintf("GO:%07d", 6950 + k))))
write.csv(g2go, file.path(out, "gene_to_go.csv"), row.names = FALSE)
write.table(data.frame(gene_id = genes, length = len), file.path(out, "gene_lengths.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat("sintético em", out, "\n")
