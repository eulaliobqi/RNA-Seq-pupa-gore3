#!/usr/bin/env Rscript
# Figuras finais por contraste: volcano, MA, barra up/down e heatmap dos 50 genes mais significativos.
suppressMessages({ library(optparse); library(ggplot2); library(ggrepel); library(pheatmap) })
o <- parse_args(OptionParser(option_list = list(
  make_option("--deseq2_dir"), make_option("--samplesheet"), make_option("--outdir", default = "."),
  make_option("--padj", type = "double", default = 0.05), make_option("--lfc", type = "double", default = 1))))
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE)
th <- theme_bw(12) + theme(panel.grid.minor = element_blank())
cols <- c(up = "#D6604D", down = "#2166AC", ns = "#BBBBBB")
ss <- read.delim(o$samplesheet, colClasses = "character")
vst <- read.csv(file.path(o$deseq2_dir, "vst_model.csv"), check.names = FALSE); rownames(vst) <- vst$gene_id; vst$gene_id <- NULL
for (f in list.files(o$deseq2_dir, pattern = "^deseq2_.*_all\\.csv$", full.names = TRUE)) {
  id <- sub("^deseq2_(.*)_all\\.csv$", "\\1", basename(f)); d <- read.csv(f); d <- d[!is.na(d$padj), ]
  nu <- sum(d$regulation == "up"); nd <- sum(d$regulation == "down")
  top <- head(d[d$regulation != "ns", ], 10)
  v <- ggplot(d, aes(log2FoldChange, -log10(padj), colour = regulation)) + geom_point(alpha = .6, size = 1.1) +
    geom_vline(xintercept = c(-o$lfc, o$lfc), linetype = 2, colour = "grey40") +
    geom_hline(yintercept = -log10(o$padj), linetype = 2, colour = "grey40") +
    geom_text_repel(data = top, aes(label = gene_id), size = 2.4, max.overlaps = 15, show.legend = FALSE) +
    scale_colour_manual(values = cols) + labs(title = paste("Volcano:", id), subtitle = sprintf("%d up | %d down", nu, nd)) + th
  ggsave(file.path(o$outdir, sprintf("volcano_%s.png", id)), v, width = 8, height = 6, dpi = 300)
  ggsave(file.path(o$outdir, sprintf("volcano_%s.pdf", id)), v, width = 8, height = 6)
  ma <- ggplot(d, aes(log10(baseMean + 1), log2FoldChange, colour = regulation)) + geom_point(alpha = .5, size = 1) +
    scale_colour_manual(values = cols) + geom_hline(yintercept = 0) + labs(title = paste("MA:", id)) + th
  ggsave(file.path(o$outdir, sprintf("ma_%s.png", id)), ma, width = 7, height = 5, dpi = 300)
  sig <- head(d$gene_id[d$regulation != "ns"], 50)
  if (length(sig) >= 2) {
    m <- as.matrix(vst[sig, , drop = FALSE]); m <- t(scale(t(m)))
    ann <- data.frame(condition = ss$condition, lote = ss$lote, row.names = ss$sample)
    png(file.path(o$outdir, sprintf("heatmap_top50_%s.png", id)), width = 1800, height = 2200, res = 250)
    pheatmap(m, annotation_col = ann[colnames(m), , drop = FALSE], show_rownames = TRUE, fontsize_row = 6,
             main = paste("Top genes DE:", id)); invisible(dev.off())
  }
}
