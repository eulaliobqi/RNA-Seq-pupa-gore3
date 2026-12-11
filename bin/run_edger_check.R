#!/usr/bin/env Rscript
# Checagem de robustez: edgeR quasi-likelihood sobre contagens length-scaled TPM
# (tximport). Compara com o DESeq2 (padj<alpha e |LFC|>=lfc nos dois motores).
suppressMessages({ library(optparse); library(edgeR) })
o <- parse_args(OptionParser(option_list = list(
  make_option("--txi_rds"), make_option("--samplesheet"), make_option("--contrasts"),
  make_option("--deseq2_dir"), make_option("--outdir", default = "."),
  make_option("--padj", type = "double", default = 0.05), make_option("--lfc", type = "double", default = 1),
  make_option("--use_batch", default = "true"))))
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE)
txi <- readRDS(o$txi_rds); ss <- read.delim(o$samplesheet, colClasses = "character")
ct <- read.delim(o$contrasts)
y <- DGEList(round(txi$counts)); cond <- factor(ss$condition, levels = unique(c(ct$group_ref[1], ss$condition)))
lote <- factor(ss$lote)
use_b <- tolower(o$use_batch) == "true" && nlevels(lote) > 1
des <- if (use_b) model.matrix(~ lote + cond) else model.matrix(~ cond)
if (qr(des)$rank < ncol(des)) des <- model.matrix(~ cond)
colnames(des) <- sub("^cond", "", colnames(des))
keep <- filterByExpr(y, group = cond); y <- y[keep, , keep.lib.sizes = FALSE]
y <- calcNormFactors(y); y <- estimateDisp(y, des); fit <- glmQLFit(y, des, robust = TRUE)
res <- data.frame()
for (i in seq_len(nrow(ct))) {
  id <- ct$contrast_id[i]; tr <- ct$group_test[i]; rf <- ct$group_ref[i]
  cm <- rep(0, ncol(des)); names(cm) <- colnames(des)
  cm[tr] <- 1; if (rf %in% names(cm)) cm[rf] <- -1
  tt <- topTags(glmQLFTest(fit, contrast = cm), n = Inf)$table
  tt$gene_id <- rownames(tt); tt$regulation <- "ns"
  tt$regulation[tt$FDR < o$padj & tt$logFC >=  o$lfc] <- "up"
  tt$regulation[tt$FDR < o$padj & tt$logFC <= -o$lfc] <- "down"
  write.csv(tt, file.path(o$outdir, sprintf("edger_%s_all.csv", id)), row.names = FALSE)
  d <- read.csv(file.path(o$deseq2_dir, sprintf("deseq2_%s_all.csv", id)))
  a <- d$gene_id[d$regulation != "ns"]; b <- tt$gene_id[tt$regulation != "ns"]
  both <- length(intersect(a, b))
  res <- rbind(res, data.frame(contraste = id, deseq2 = length(a), edger = length(b), intersecao = both,
                               jaccard = round(both / max(1, length(union(a, b))), 3)))
}
write.csv(res, file.path(o$outdir, "concordancia_deseq2_edger.csv"), row.names = FALSE)
print(res)
