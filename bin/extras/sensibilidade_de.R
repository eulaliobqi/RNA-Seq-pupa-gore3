#!/usr/bin/env Rscript
# Sensibilidade da DE por replica e por modelo (licao da lagarta: ID-8 sustentava 83% das chamadas do contraste Benzamidina).
# Cenarios: completo | sem bib. 18 | sem bib. 11 | sem lote (~condition). DE = padj<0,05 e |log2FC| (nao encolhido)>=1;
# o LFC nao encolhido e declarado como simplificacao: serve para comparar cenarios, nao substitui a DE oficial.
# Saida: Jaccard e correlacao de log2FC de cada cenario contra o completo, por contraste.
suppressMessages({ library(optparse); library(DESeq2) })
o <- parse_args(OptionParser(option_list = list(make_option("--dds_rds"), make_option("--contrasts"), make_option("--outdir", default = "."), make_option("--drop", default = "18,11"))))
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE); set.seed(1)
dds0 <- readRDS(o$dds_rds); ct <- read.delim(o$contrasts, stringsAsFactors = FALSE)
dds0$condition <- relevel(droplevels(dds0$condition), ref = ct$group_ref[1])
fit <- function(drop = character(0), use_lote = TRUE) {
  d <- dds0[, !(colnames(dds0) %in% drop)]; d$condition <- droplevels(d$condition); d$lote <- droplevels(d$lote)
  keep <- rowSums(counts(d) >= 10) >= min(table(d$condition)); d <- d[keep, ]
  des <- ~ condition
  if (use_lote && nlevels(d$lote) > 1) { mm <- model.matrix(~ lote + condition, as.data.frame(colData(d))); if (qr(mm)$rank == ncol(mm)) des <- ~ lote + condition }
  design(d) <- des; d <- DESeq(d, quiet = TRUE)
  res <- lapply(seq_len(nrow(ct)), function(i) {
    if (!all(c(ct$group_test[i], ct$group_ref[i]) %in% levels(d$condition))) return(NULL)
    r <- as.data.frame(results(d, contrast = c("condition", ct$group_test[i], ct$group_ref[i]))); r$gene_id <- rownames(r); r })
  names(res) <- ct$contrast_id; list(res = res, design = deparse(des), n = ncol(d))
}
cen <- list(completo = fit(), sem_18 = fit("18"), sem_11 = fit("11"), sem_lote = fit(use_lote = FALSE))
de <- function(r) if (is.null(r)) NULL else r$gene_id[!is.na(r$padj) & r$padj < 0.05 & abs(r$log2FoldChange) >= 1]
out <- data.frame()
for (cid in ct$contrast_id) for (s in names(cen)) {
  a <- cen$completo$res[[cid]]; b <- cen[[s]]$res[[cid]]
  if (is.null(b)) next
  A <- de(a); B <- de(b); m <- merge(a[, c("gene_id", "log2FoldChange")], b[, c("gene_id", "log2FoldChange")], by = "gene_id")
  out <- rbind(out, data.frame(contraste = cid, cenario = s, desenho = cen[[s]]$design, n_amostras = cen[[s]]$n, n_de_completo = length(A), n_de_cenario = length(B),
    interseccao = length(intersect(A, B)), jaccard = round(length(intersect(A, B)) / max(length(union(A, B)), 1), 3),
    frac_do_completo_mantida = round(length(intersect(A, B)) / max(length(A), 1), 3), cor_log2fc = round(cor(m[, 2], m[, 3], use = "complete.obs"), 3)))
}
write.csv(out, file.path(o$outdir, "sensibilidade_de.csv"), row.names = FALSE); print(out, row.names = FALSE)
