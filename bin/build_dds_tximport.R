#!/usr/bin/env Rscript
# Salmon -> tximport -> DESeqDataSet (offset de comprimento por amostra/gene).
# Também escreve matrizes gene-nível (contagens, TPM, length-scaled) para
# inspeção e para o motor de checagem (edgeR).
suppressMessages({ library(optparse); library(tximport); library(DESeq2) })
o <- parse_args(OptionParser(option_list = list(
  make_option("--salmon_dir"), make_option("--tx2gene"), make_option("--samplesheet"),
  make_option("--outdir", default = "."))))
dir.create(o$outdir, showWarnings = FALSE, recursive = TRUE)

ss <- read.delim(o$samplesheet, stringsAsFactors = FALSE, colClasses = "character")
files <- file.path(o$salmon_dir, ss$sample, "quant.sf")
names(files) <- ss$sample
if (any(!file.exists(files))) stop("quant.sf ausente: ", paste(names(files)[!file.exists(files)], collapse = ", "))
tx2gene <- read.table(o$tx2gene, sep = "\t", quote = "", col.names = c("transcript_id", "gene_id"))

txi    <- tximport(files, type = "salmon", tx2gene = tx2gene)
txi_ls <- tximport(files, type = "salmon", tx2gene = tx2gene, countsFromAbundance = "lengthScaledTPM")
cat(nrow(txi$counts), "genes x", ncol(txi$counts), "amostras\n")

cd <- data.frame(row.names = ss$sample, condition = factor(ss$condition), lote = factor(ss$lote))
dds <- DESeqDataSetFromTximport(txi, colData = cd, design = ~ 1)
saveRDS(dds, file.path(o$outdir, "dds_raw.rds"))
saveRDS(txi_ls, file.path(o$outdir, "txi_lengthscaled.rds"))
w <- function(m, f) write.csv(cbind(gene_id = rownames(m), as.data.frame(m)), file.path(o$outdir, f), row.names = FALSE)
w(round(txi$counts), "gene_counts.csv")
w(txi$abundance, "gene_tpm.csv")
w(round(txi_ls$counts), "gene_counts_lengthscaled.csv")
writeLines(capture.output(sessionInfo()), file.path(o$outdir, "sessionInfo_tximport.txt"))
