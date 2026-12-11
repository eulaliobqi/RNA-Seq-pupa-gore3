#!/usr/bin/env Rscript
# ORA com correção de viés de comprimento (goseq), separado up/down por contraste.
# Universo = genes testados (padj não-NA) no contraste. Termos-raiz/genéricos removidos.
suppressPackageStartupMessages({ library(optparse); library(goseq) })
o <- parse_args(OptionParser(option_list = list(
  make_option("--deseq2_dir"), make_option("--lengths"), make_option("--g2go"),
  make_option("--outdir", default = "."), make_option("--min_size", type = "integer", default = 10),
  make_option("--max_size", type = "integer", default = 500), make_option("--fdr", type = "double", default = 0.05),
  make_option("--min_genes", type = "integer", default = 10))))
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE)
BL <- c("GO:0008150","GO:0003674","GO:0005575","GO:0009987","GO:0008152","GO:0005488","GO:0003824",
        "GO:0044237","GO:0071704","GO:0044238","GO:0043170","GO:0050896","GO:0065007","GO:0050789",
        "GO:0009058","GO:0044249","GO:0005515","GO:0110165","GO:0005622","GO:0043226","GO:0043229")
len <- read.delim(o$lengths, stringsAsFactors = FALSE); g2go <- read.csv(o$g2go, stringsAsFactors = FALSE)
resumo <- data.frame()
for (f in list.files(o$deseq2_dir, pattern = "^deseq2_.*_all\\.csv$", full.names = TRUE)) {
  id <- sub("^deseq2_(.*)_all\\.csv$", "\\1", basename(f)); d <- read.csv(f)
  d <- d[!is.na(d$padj), ]; uni <- d$gene_id
  gg <- g2go[g2go$gene_id %in% uni & !(g2go$go_id %in% BL), ]
  sz <- table(gg$go_id); ok <- names(sz)[sz >= o$min_size & sz <= o$max_size]
  gg <- gg[gg$go_id %in% ok, ]; cat2gene <- split(gg$gene_id, gg$go_id)
  L <- setNames(len$length[match(uni, len$gene_id)], uni); L[is.na(L)] <- median(L, na.rm = TRUE)
  for (dir in c("up", "down")) {
    tgt <- d$gene_id[d$regulation == dir]
    if (length(tgt) < o$min_genes) { cat(sprintf("%s %s: n=%d < %d, pulado\n", id, dir, length(tgt), o$min_genes)); next }
    v <- setNames(as.integer(uni %in% tgt), uni)
    pwf <- nullp(v, bias.data = L, plot.fit = FALSE)
    r <- goseq(pwf, gene2cat = cat2gene)
    r$padj <- p.adjust(r$over_represented_pvalue, "BH")
    write.csv(r, file.path(o$outdir, sprintf("goseq_%s_%s_all.csv", id, dir)), row.names = FALSE)
    resumo <- rbind(resumo, data.frame(contraste = id, direcao = dir, n_genes = length(tgt),
      termos = nrow(r), n_sig = sum(r$padj < o$fdr, na.rm = TRUE)))
  }
}
write.csv(resumo, file.path(o$outdir, "resumo_goseq.csv"), row.names = FALSE); print(resumo)
