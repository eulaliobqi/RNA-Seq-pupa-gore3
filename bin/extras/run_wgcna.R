#!/usr/bin/env Rscript
# Coexpressao (WGCNA) para a pupa. Portado de nova-analise/bin/run_wgcna_m1.R (lagarta).
# VST (blind=FALSE) do dds com offset avgTxLength do tximport; efeito de `lote` removido
# da VST (limma::removeBatchEffect) preservando `condition`, depois de ajustar o DESeq2
# sob ~lote+condition. Rede signed, minModuleSize 30, mergeCutHeight 0,25, soft power por
# topologia livre de escala (alvo R2>=0,80). Com 12 amostras e n=3/grupo a rede e
# EXPLORATORIA (a lagarta teve 1 de 116 correlacoes modulo-tratamento sobrevivendo ao FDR).
suppressMessages({ library(optparse); library(DESeq2); library(WGCNA); library(limma) })
options(stringsAsFactors = FALSE)
opt <- parse_args(OptionParser(option_list = list(
  make_option("--dds_rds"), make_option("--outdir", default = "."),
  make_option("--count_min", type = "integer", default = 10),
  make_option("--min_module_size", type = "integer", default = 30),
  make_option("--merge_cut_height", type = "double", default = 0.25),
  make_option("--threads", type = "integer", default = 12))))
dir.create(opt$outdir, showWarnings = FALSE, recursive = TRUE)
enableWGCNAThreads(nThreads = opt$threads); set.seed(20261212)

dds <- readRDS(opt$dds_rds)
stopifnot(!is.null(assays(dds)[["avgTxLength"]]))
dds$condition <- droplevels(dds$condition)
n0 <- nrow(dds); dds <- dds[rowSums(counts(dds)) >= opt$count_min, ]
cat(sprintf("filtro rowSums >= %d: %d -> %d genes, %d amostras\n", opt$count_min, n0, nrow(dds), ncol(dds)))
des <- ~ condition
if (nlevels(dds$lote) > 1) {
  mm <- model.matrix(~ lote + condition, as.data.frame(colData(dds)))
  if (qr(mm)$rank == ncol(mm)) des <- ~ lote + condition
}
cat("desenho:", deparse(des), "\n"); design(dds) <- des
dds <- DESeq(dds, quiet = TRUE)
v <- assay(vst(dds, blind = FALSE))
if (identical(des, ~ lote + condition))
  v <- removeBatchEffect(v, batch = colData(dds)$lote, design = model.matrix(~condition, data = as.data.frame(colData(dds))))
expr <- t(v)
gsg <- goodSamplesGenes(expr, verbose = 0)
if (!gsg$allOK) expr <- expr[gsg$goodSamples, gsg$goodGenes]
powers <- c(1:10, seq(12, 30, 2))
sft <- pickSoftThreshold(expr, powerVector = powers, networkType = "signed", verbose = 0)
r2 <- -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2]
ok <- which(r2 >= 0.80)
power <- if (length(ok)) sft$fitIndices$Power[min(ok)] else sft$fitIndices$Power[which.max(r2)]
r2e <- r2[which(sft$fitIndices$Power == power)]
cat(sprintf("soft power: %d (R2=%.4f)\n", power, r2e))
net <- blockwiseModules(expr, power = power, networkType = "signed", TOMType = "signed",
  minModuleSize = opt$min_module_size, mergeCutHeight = opt$merge_cut_height, numericLabels = FALSE,
  pamRespectsDendro = FALSE, saveTOMs = FALSE, maxBlockSize = 20000, verbose = 0)
MEs <- orderMEs(moduleEigengenes(expr, net$colors)$eigengenes)
meta <- as.data.frame(colData(dds)); meta <- meta[rownames(expr), , drop = FALSE]
tr <- sapply(unique(as.character(meta$condition)), function(g) as.integer(meta$condition == g)); rownames(tr) <- rownames(meta)
cr <- cor(MEs, tr, use = "p"); pv <- corPvalueStudent(cr, nrow(expr))
qv <- matrix(p.adjust(as.vector(pv), method = "BH"), nrow = nrow(pv), dimnames = dimnames(pv))
w <- function(x, f, rn = FALSE) write.csv(x, file.path(opt$outdir, f), row.names = rn)
w(sft$fitIndices, "soft_threshold_fit_indices.csv"); w(data.frame(gene_id = colnames(expr), module = net$colors), "wgcna_modules.csv")
w(as.data.frame(cr), "module_trait_cor.csv", TRUE); w(as.data.frame(pv), "module_trait_pvalue.csv", TRUE); w(as.data.frame(qv), "module_trait_padj.csv", TRUE)
saveRDS(list(net = net, power = power, meta = meta, MEs = MEs), file.path(opt$outdir, "wgcna_net.rds"))
for (dev in c("pdf", "png")) {
  if (dev == "pdf") pdf(file.path(opt$outdir, "dendrograma_modulos.pdf"), width = 12, height = 6) else png(file.path(opt$outdir, "dendrograma_modulos.png"), width = 1400, height = 700)
  plotDendroAndColors(net$dendrograms[[1]], net$colors[net$blockGenes[[1]]], "Modulos", dendroLabels = FALSE, hang = 0.03, addGuide = TRUE, guideHang = 0.05, main = "Dendrograma de genes e modulos")
  dev.off()
}
resumo <- data.frame(metrica = c("genes na rede", "power", "R2", "modulos (sem grey)", "maior modulo (genes)", "grey (genes)", "pares modulo x grupo p<0,05", "pares modulo x grupo padj<0,05"),
  valor = c(length(net$colors), power, round(r2e, 4), length(unique(net$colors)) - ("grey" %in% net$colors),
            max(table(net$colors[net$colors != "grey"])), sum(net$colors == "grey"), sum(pv < 0.05), sum(qv < 0.05)))
w(resumo, "resumo_wgcna.csv"); print(resumo, row.names = FALSE)
