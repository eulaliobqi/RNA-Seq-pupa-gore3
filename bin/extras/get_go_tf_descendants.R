#!/usr/bin/env Rscript
# P9 — GO:0003700 (atividade de fator de transcrição de ligação a DNA) +
# todos os descendentes, via GO.db (GOMFOFFSPRING) — não digitado à mão.
suppressMessages(library(GO.db))

args <- commandArgs(trailingOnly = TRUE)
OUT <- args[1]

raiz <- "GO:0003700"
desc <- tryCatch(get(raiz, GOMFOFFSPRING), error = function(e) character(0))
todos <- c(raiz, desc)
writeLines(todos, OUT)
cat(sprintf("GO:0003700 + %d descendentes = %d termos\n", length(desc), length(todos)))
