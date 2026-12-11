#!/usr/bin/env Rscript
# GSEA (fgsea) sobre o ranking completo (estatística de Wald do DESeq2), GO curado.
suppressPackageStartupMessages({ library(optparse); library(fgsea) })
o <- parse_args(OptionParser(option_list = list(
  make_option("--deseq2_dir"), make_option("--g2go"), make_option("--outdir", default = "."),
  make_option("--min_size", type = "integer", default = 10), make_option("--max_size", type = "integer", default = 500))))
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE)
BL <- c("GO:0008150","GO:0003674","GO:0005575","GO:0009987","GO:0008152","GO:0005488","GO:0003824",
        "GO:0044237","GO:0071704","GO:0044238","GO:0043170","GO:0050896","GO:0065007","GO:0050789",
        "GO:0009058","GO:0044249","GO:0005515","GO:0110165","GO:0005622","GO:0043226","GO:0043229")
g2go <- read.csv(o$g2go, stringsAsFactors = FALSE); g2go <- g2go[!(g2go$go_id %in% BL), ]
paths <- split(g2go$gene_id, g2go$go_id)
resumo <- data.frame()
for (f in list.files(o$deseq2_dir, pattern = "^deseq2_.*_all\\.csv$", full.names = TRUE)) {
  id <- sub("^deseq2_(.*)_all\\.csv$", "\\1", basename(f)); d <- read.csv(f)
  d <- d[!is.na(d$stat), ]; rk <- setNames(d$stat, d$gene_id); rk <- rk[!duplicated(names(rk))]
  set.seed(1)
  r <- fgseaMultilevel(paths, rk, minSize = o$min_size, maxSize = o$max_size, eps = 0)
  r <- r[order(r$padj), ]; r$leadingEdge <- vapply(r$leadingEdge, paste, "", collapse = ";")
  write.csv(r, file.path(o$outdir, sprintf("fgsea_%s.csv", id)), row.names = FALSE)
  resumo <- rbind(resumo, data.frame(contraste = id, termos = nrow(r), n_sig_fdr05 = sum(r$padj < 0.05, na.rm = TRUE),
                                     pos = sum(r$padj < 0.05 & r$NES > 0, na.rm = TRUE), neg = sum(r$padj < 0.05 & r$NES < 0, na.rm = TRUE)))
}
write.csv(resumo, file.path(o$outdir, "resumo_fgsea.csv"), row.names = FALSE); print(resumo)
