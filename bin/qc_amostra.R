#!/usr/bin/env Rscript
# QC de amostra ANTES de qualquer teste: PCA (VST, 500 genes mais variáveis),
# heatmap de distâncias, clustering e distância de Cook máxima por amostra.
suppressMessages({ library(optparse); library(DESeq2); library(ggplot2); library(ggrepel); library(pheatmap) })
o <- parse_args(OptionParser(option_list = list(
  make_option("--dds_rds"), make_option("--outdir", default = "."))))
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE)
set.seed(1)

dds <- readRDS(o$dds_rds)
dds <- dds[rowSums(counts(dds)) > 0, ]
dds$condition <- droplevels(dds$condition)
vsd <- vst(dds, blind = TRUE)
m <- assay(vsd)
write.csv(cbind(gene_id = rownames(m), as.data.frame(m)), file.path(o$outdir, "vst_blind.csv"), row.names = FALSE)

top <- order(matrixStats::rowVars(m), decreasing = TRUE)[seq_len(min(500, nrow(m)))]
pc  <- prcomp(t(m[top, ]))
pv  <- round(100 * pc$sdev^2 / sum(pc$sdev^2), 1)
df  <- data.frame(sample = colnames(m), PC1 = pc$x[, 1], PC2 = pc$x[, 2],
                  condition = as.character(dds$condition), lote = as.character(dds$lote))
write.csv(df, file.path(o$outdir, "pca_coords.csv"), row.names = FALSE)
p <- ggplot(df, aes(PC1, PC2, colour = condition, shape = lote, label = sample)) +
  geom_point(size = 4) + geom_text_repel(show.legend = FALSE, size = 3.5) +
  labs(x = sprintf("PC1 (%.1f%%)", pv[1]), y = sprintf("PC2 (%.1f%%)", pv[2]),
       title = "PCA das amostras (VST, top 500 genes)") + theme_bw(12)
ggsave(file.path(o$outdir, "pca_amostras.png"), p, width = 7, height = 6, dpi = 300)
ggsave(file.path(o$outdir, "pca_amostras.pdf"), p, width = 7, height = 6)

d <- as.matrix(dist(t(m)))
ann <- data.frame(condition = dds$condition, lote = dds$lote, row.names = colnames(m))
png(file.path(o$outdir, "distancia_amostras.png"), width = 1800, height = 1600, res = 250)
pheatmap(d, annotation_col = ann, clustering_method = "ward.D2", main = "Distância entre amostras (VST)")
invisible(dev.off())

design(dds) <- ~ 1
fit <- DESeq(dds, quiet = TRUE, fitType = "parametric")
ck  <- apply(assays(fit)[["cooks"]], 2, max, na.rm = TRUE)
txt <- c("QC de amostra", paste(sprintf("  %s: Cook max = %.2f", names(ck), ck), collapse = "\n"),
         "", "Nenhuma amostra é removida automaticamente: decisão exige justificativa técnica",
         "(PCA, correlação, mapeamento, rRNA) registrada no README/relatório.")
writeLines(txt, file.path(o$outdir, "qc_amostra_summary.txt"))
cat(txt, sep = "\n")
