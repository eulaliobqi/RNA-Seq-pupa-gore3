#!/usr/bin/env Rscript
# Figuras de conferência por etapa a partir das tabelas de stage_tables.py.
# Uso: stage_figures.R {qc|align|quant} TABELAS_DIR FIG_DIR
suppressMessages({ library(ggplot2); library(dplyr); library(tidyr) })
a <- commandArgs(TRUE); stage <- a[1]; tab <- a[2]; out <- a[3]; dir.create(out, recursive = TRUE, showWarnings = FALSE)
pal <- c(Control = "#4D4D4D", Benzamidine = "#E69F00", SKTI = "#009E73", GORE3 = "#CC3311")
th <- theme_bw(12) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank())
rd <- function(f) { d <- read.delim(file.path(tab, f)); d$sample <- factor(d$sample, levels = unique(d$sample[order(d$sample)])); d$condition <- factor(d$condition, levels = names(pal)); d$sample <- factor(d$sample, levels = as.character(sort(unique(as.numeric(as.character(d$sample)))))); d }
sv <- function(p, n, w = 8, h = 5) { ggsave(file.path(out, paste0(n, ".png")), p, width = w, height = h, dpi = 300); ggsave(file.path(out, paste0(n, ".pdf")), p, width = w, height = h) }
fill <- scale_fill_manual(values = pal, name = "Grupo")
if (stage == "qc") {
  d <- rd("qc_fastp.tsv")
  l <- d |> select(sample, condition, reads_before, reads_after) |> pivot_longer(starts_with("reads"), names_to = "etapa", values_to = "reads") |>
    mutate(etapa = recode(etapa, reads_before = "Antes do fastp", reads_after = "Depois do fastp"), reads = reads / 1e6)
  sv(ggplot(l, aes(sample, reads, fill = condition, alpha = etapa)) + geom_col(position = "identity") + fill +
       scale_alpha_manual(values = c("Antes do fastp" = .35, "Depois do fastp" = 1), name = NULL) +
       labs(x = "Biblioteca", y = "Reads (milhões, R1+R2)", title = "Reads por biblioteca antes e depois da trimagem") + th, "fig_qc1_reads")
  m <- d |> select(sample, condition, lote, q30_after, dup_pct, adapter_pct, gc_after) |> pivot_longer(c(q30_after, dup_pct, adapter_pct, gc_after)) |>
    mutate(name = recode(name, q30_after = "Q30 após trimagem (%)", dup_pct = "Duplicação estimada (%)", adapter_pct = "Reads com adaptador removido (%)", gc_after = "GC (%)"))
  sv(ggplot(m, aes(sample, value, colour = condition, shape = lote)) + geom_point(size = 3) + facet_wrap(~name, scales = "free_y") +
       scale_colour_manual(values = pal, name = "Grupo") + labs(x = "Biblioteca", y = NULL, shape = "Corrida", title = "Métricas de qualidade (fastp)") + th, "fig_qc2_metricas", 10, 6.5)
} else if (stage == "align") {
  d <- rd("align_star.tsv")
  l <- d |> mutate(outros = too_many_pct + unmapped_other_pct) |> select(sample, condition, unique_pct, multi_pct, outros, unmapped_short_pct) |>
    pivot_longer(c(unique_pct, multi_pct, outros, unmapped_short_pct)) |>
    mutate(name = factor(recode(name, unique_pct = "Único", multi_pct = "Múltiplo", outros = "Muitos loci/outros", unmapped_short_pct = "Não mapeado: curto"),
                         levels = c("Não mapeado: curto", "Muitos loci/outros", "Múltiplo", "Único")))
  sv(ggplot(l, aes(sample, value, fill = name)) + geom_col() + scale_fill_manual(values = c(Único = "#2166AC", Múltiplo = "#92C5DE", "Muitos loci/outros" = "#BBBBBB", "Não mapeado: curto" = "#D6604D"), name = NULL) +
       labs(x = "Biblioteca", y = "% das reads de entrada", title = "Mapeamento STAR 2-pass") + th, "fig_align1_mapeamento")
  s <- rd("align_strandedness.tsv")
  sv(ggplot(s, aes(sample, frac_reverse, fill = condition)) + geom_col() + fill + geom_hline(yintercept = c(.2, .8), linetype = 2) +
       scale_y_continuous(limits = c(0, 1)) + labs(x = "Biblioteca", y = "Fração de reads atribuídas em -s 2 (reverse)", title = "Strandedness: reverse ≥ 0,8 (TruSeq stranded)") + th, "fig_align2_strandedness")
} else if (stage == "quant") {
  d <- rd("quant_salmon.tsv")
  sv(ggplot(d, aes(sample, pct_mapped, fill = condition)) + geom_col() + fill + labs(x = "Biblioteca", y = "% mapeado (Salmon)", title = "Mapeamento Salmon (selective alignment, decoy)") + th, "fig_quant1_salmon")
  if (file.exists(file.path(tab, "quant_featurecounts.tsv"))) {
    f <- rd("quant_featurecounts.tsv")
    sv(ggplot(f, aes(sample, assigned_pct, fill = condition)) + geom_col() + fill + labs(x = "Biblioteca", y = "% atribuído a genes (featureCounts)", title = "featureCounts: reads atribuídas a genes") + th, "fig_quant2_featurecounts")
  }
}
cat("figuras em", out, "\n")
