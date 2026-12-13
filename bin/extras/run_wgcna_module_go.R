#!/usr/bin/env Rscript
# P8 — enriquecimento GO dos módulos WGCNA (M1) que têm correlação
# significativa com algum grupo (padj<0,05) — critério data-driven no
# lugar da seleção por enriquecimento de tripsina do projeto antigo (fora
# de escopo aqui, curadoria da família não incluída). Reaproveita a
# mesma curadoria de GO obsoleto de P7 (gene_to_go_curado.csv), não
# recura a anotação de novo.
suppressMessages({
  library(clusterProfiler)
})
options(stringsAsFactors = FALSE)

args <- commandArgs(trailingOnly = TRUE)
MODULES  <- args[1]  # wgcna_modules.csv
PADJ     <- args[2]  # module_trait_padj.csv
G2GO_CUR <- args[3]
OUT      <- args[4]
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

mod_df <- read.csv(MODULES)
padj <- read.csv(PADJ, row.names = 1)
universo <- mod_df$gene_id

modulos_sig <- rownames(padj)[apply(padj, 1, function(r) any(r < 0.05, na.rm = TRUE))]
modulos_sig <- gsub("^ME", "", modulos_sig)
modulos_sig <- setdiff(unique(modulos_sig), "grey")
cat(sprintf("Módulos com correlação significativa a algum grupo (padj<0,05): %s\n",
            paste(modulos_sig, collapse = ", ")))
if (length(modulos_sig) == 0) {
  cat("Nenhum módulo com correlação significativa — nada a enriquecer.\n")
  quit(status = 0)
}

g2go <- read.csv(G2GO_CUR, stringsAsFactors = FALSE)
term2gene <- g2go[, c("go_id", "gene_id")]

resumo <- data.frame()
for (mo in modulos_sig) {
  gs <- mod_df$gene_id[mod_df$module == mo]
  cat(sprintf("\n--- módulo %s: %d genes ---\n", mo, length(gs)))
  ego <- tryCatch(
    enricher(gene = gs, universe = universo, TERM2GENE = term2gene,
             pvalueCutoff = 0.05, qvalueCutoff = 1, pAdjustMethod = "BH", minGSSize = 5),
    error = function(e) { message("enricher falhou: ", conditionMessage(e)); NULL }
  )
  n_sig <- 0
  if (!is.null(ego) && nrow(as.data.frame(ego)) > 0) {
    df <- as.data.frame(ego)
    write.csv(df, file.path(OUT, sprintf("GO_module_%s.csv", mo)), row.names = FALSE)
    n_sig <- nrow(df)
    cat(sprintf("%d termos GO significativos\n", n_sig))
  } else {
    cat("nenhum termo GO significativo\n")
  }
  resumo <- rbind(resumo, data.frame(module = mo, module_size = length(gs), go_terms_sig = n_sig))
}
write.csv(resumo, file.path(OUT, "resumo_go_modulos.csv"), row.names = FALSE)
cat("\nResumo:\n"); print(resumo, row.names = FALSE)
