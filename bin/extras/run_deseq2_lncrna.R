#!/usr/bin/env Rscript
# DE dos candidatos a lncRNA: mesma estatistica oficial da DE de genes (Wald contra zero +
# LFC encolhido; padj<0,05 e |LFC|>=1; up/down separados), mesmos contrastes e desenho
# (~lote+condition quando estimavel) sobre a matriz de contagem de TRANSCRITOS do
# StringTie/prepDE.py (sem offset avgTxLength: tipo de dado diferente, declarado).
suppressMessages({ library(optparse); library(DESeq2) })
o <- parse_args(OptionParser(option_list = list(
  make_option("--counts_matrix"), make_option("--lncrna_ids"), make_option("--samplesheet"),
  make_option("--contrasts"), make_option("--outdir", default = "."),
  make_option("--padj", type = "double", default = 0.05), make_option("--lfc", type = "double", default = 1),
  make_option("--count_min", type = "integer", default = 20))))
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE); set.seed(1)
cnt <- read.csv(o$counts_matrix, row.names = 1, check.names = FALSE)
ids <- readLines(o$lncrna_ids); cnt <- as.matrix(cnt[rownames(cnt) %in% ids, , drop = FALSE])
cat(sprintf("candidatos na matriz: %d/%d\n", nrow(cnt), length(ids)))
ss <- read.delim(o$samplesheet, stringsAsFactors = FALSE); ss <- ss[ss$include == 1 & as.character(ss$sample) %in% colnames(cnt), ]
cnt <- cnt[, as.character(ss$sample), drop = FALSE]
ct <- read.delim(o$contrasts, stringsAsFactors = FALSE)
cd <- data.frame(row.names = as.character(ss$sample), condition = relevel(factor(ss$condition), ref = ct$group_ref[1]), lote = factor(ss$lote))
des <- ~ condition
if (nlevels(cd$lote) > 1 && qr(model.matrix(~ lote + condition, cd))$rank == ncol(model.matrix(~ lote + condition, cd))) des <- ~ lote + condition
cat("desenho:", deparse(des), "\n")
dds <- DESeqDataSetFromMatrix(round(cnt), cd, design = des)
dds <- dds[rowSums(counts(dds)) >= o$count_min, ]; cat("lncRNAs apos filtro:", nrow(dds), "\n")
dds <- DESeq(dds)
resumo <- data.frame()
for (i in seq_len(nrow(ct))) {
  id <- ct$contrast_id[i]; tr <- ct$group_test[i]; rf <- ct$group_ref[i]
  raw <- results(dds, contrast = c("condition", tr, rf), alpha = o$padj)
  coef <- paste0("condition_", tr, "_vs_", rf)
  shr <- if (coef %in% resultsNames(dds)) lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE) else lfcShrink(dds, contrast = c("condition", tr, rf), type = "ashr", quiet = TRUE)
  df <- as.data.frame(shr); df$transcript_id <- rownames(df)
  df$stat <- as.data.frame(raw)[df$transcript_id, "stat"]; df$padj_raw <- as.data.frame(raw)[df$transcript_id, "padj"]
  padj <- if ("padj" %in% names(df)) df$padj else df$padj_raw; df$padj <- ifelse(is.na(padj), df$padj_raw, padj)
  df$regulation <- "ns"
  df$regulation[!is.na(df$padj) & df$padj < o$padj & df$log2FoldChange >= o$lfc] <- "up"
  df$regulation[!is.na(df$padj) & df$padj < o$padj & df$log2FoldChange <= -o$lfc] <- "down"
  write.csv(df, file.path(o$outdir, sprintf("lncrna_de_%s_all.csv", id)), row.names = FALSE)
  write.csv(df[df$regulation != "ns", ], file.path(o$outdir, sprintf("lncrna_de_%s_sig.csv", id)), row.names = FALSE)
  resumo <- rbind(resumo, data.frame(contraste = id, testados = sum(!is.na(df$padj)), up = sum(df$regulation == "up"), down = sum(df$regulation == "down")))
}
write.csv(resumo, file.path(o$outdir, "resumo_lncrna_de.csv"), row.names = FALSE); print(resumo)
