#!/usr/bin/env Rscript
# DESeq2 guiado pela samplesheet + tabela de contrastes.
#  - desenho: ~ lote + condition se o lote tem >1 nível e é estimável; senão ~ condition
#  - filtro: >= `min_count` contagens em pelo menos n_min amostras (n_min = menor grupo)
#  - teste: Wald contra zero; LFC encolhido (apeglm para coeficiente; ashr para contraste
#    entre dois níveis não-referência) define a lista de DE: padj<alpha & |LFC|>=lfc
suppressMessages({ library(optparse); library(DESeq2) })
o <- parse_args(OptionParser(option_list = list(
  make_option("--dds_rds"), make_option("--contrasts"), make_option("--outdir", default = "."),
  make_option("--padj", type = "double", default = 0.05), make_option("--lfc", type = "double", default = 1),
  make_option("--min_count", type = "integer", default = 10),
  make_option("--use_batch", default = "true"))))
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

dds <- readRDS(o$dds_rds)
dds$condition <- droplevels(dds$condition)
ct <- read.delim(o$contrasts, stringsAsFactors = FALSE)
ref0 <- ct$group_ref[1]
dds$condition <- relevel(dds$condition, ref = ref0)

n_min <- min(table(dds$condition))
keep  <- rowSums(counts(dds) >= o$min_count) >= n_min
cat(sprintf("Filtro: %d -> %d genes (>= %d contagens em >= %d amostras)\n", nrow(dds), sum(keep), o$min_count, n_min))
dds <- dds[keep, ]

des <- ~ condition
if (tolower(o$use_batch) == "true" && nlevels(dds$lote) > 1) {
  mm <- model.matrix(~ lote + condition, as.data.frame(colData(dds)))
  if (qr(mm)$rank == ncol(mm)) des <- ~ lote + condition
  else cat("AVISO: lote confundido com condition (modelo não-estimável); usando ~ condition\n")
}
cat("Desenho:", deparse(des), "\n")
design(dds) <- des
dds <- DESeq(dds)
print(resultsNames(dds))

resumo <- data.frame()
for (i in seq_len(nrow(ct))) {
  id <- ct$contrast_id[i]; tr <- ct$group_test[i]; rf <- ct$group_ref[i]
  raw <- results(dds, contrast = c("condition", tr, rf), alpha = o$padj)
  coef <- paste0("condition_", tr, "_vs_", rf)
  shr <- if (coef %in% resultsNames(dds)) lfcShrink(dds, coef = coef, type = "apeglm", quiet = TRUE)
         else lfcShrink(dds, contrast = c("condition", tr, rf), type = "ashr", quiet = TRUE)
  df <- as.data.frame(shr); df$gene_id <- rownames(df)
  df$stat <- as.data.frame(raw)[df$gene_id, "stat"]       # Wald bruto: ranking para fgsea
  df$pvalue_raw <- as.data.frame(raw)[df$gene_id, "pvalue"]
  df$padj_raw   <- as.data.frame(raw)[df$gene_id, "padj"]
  # lista oficial de DE: padj do teste de Wald (raw) + |LFC encolhido| (apeglm não gera padj, ashr gera svalue)
  padj <- if ("padj" %in% names(df)) df$padj else df$padj_raw
  df$padj <- ifelse(is.na(padj), df$padj_raw, padj)
  df <- df[, c("gene_id", setdiff(names(df), "gene_id"))]
  df <- df[order(df$padj, -abs(df$log2FoldChange)), ]
  df$regulation <- "ns"
  df$regulation[!is.na(df$padj) & df$padj < o$padj & df$log2FoldChange >=  o$lfc] <- "up"
  df$regulation[!is.na(df$padj) & df$padj < o$padj & df$log2FoldChange <= -o$lfc] <- "down"
  wr <- function(x, s) write.csv(x, file.path(o$outdir, sprintf("deseq2_%s_%s.csv", id, s)), row.names = FALSE)
  wr(df, "all"); wr(df[df$regulation != "ns", ], "sig")
  wr(df[df$regulation == "up", ], "up"); wr(df[df$regulation == "down", ], "down")
  resumo <- rbind(resumo, data.frame(contraste = id, testados = sum(!is.na(df$padj)),
    n_sig = sum(df$regulation != "ns"), up = sum(df$regulation == "up"), down = sum(df$regulation == "down")))
}
write.csv(resumo, file.path(o$outdir, "resumo_deseq2.csv"), row.names = FALSE)
print(resumo)
vsd <- assay(vst(dds, blind = FALSE))
write.csv(cbind(gene_id = rownames(vsd), as.data.frame(vsd)), file.path(o$outdir, "vst_model.csv"), row.names = FALSE)
nc <- counts(dds, normalized = TRUE)
write.csv(cbind(gene_id = rownames(nc), as.data.frame(nc)), file.path(o$outdir, "counts_normalized.csv"), row.names = FALSE)
saveRDS(dds, file.path(o$outdir, "dds_fit.rds"))
writeLines(c(paste("desenho:", deparse(des)), capture.output(sessionInfo())), file.path(o$outdir, "sessionInfo_deseq2.txt"))
