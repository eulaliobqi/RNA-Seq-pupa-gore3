#!/usr/bin/env python3
"""Constrói tx2gene.tsv (transcript_id, gene_id) a partir das linhas
"transcript" do GTF corrigido (P2). Adaptado de
fase3_blocoE/build_tx2gene.py do projeto antigo — mesma lógica, caminhos
via argv em vez de hardcoded, para uso como processo Nextflow.
"""
import csv
import re
import sys

gtf_path, out_tx2gene, out_summary = sys.argv[1], sys.argv[2], sys.argv[3]

ATTR_RE = re.compile(r'transcript_id "([^"]+)"; gene_id "([^"]+)"')

pairs = {}
with open(gtf_path, encoding="utf-8") as fh:
    for line in fh:
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9 or fields[2] != "transcript":
            continue
        m = ATTR_RE.search(fields[8])
        if not m:
            continue
        tx_id, gene_id = m.group(1), m.group(2)
        pairs[tx_id] = gene_id

with open(out_tx2gene, "w", encoding="utf-8") as fh:
    for tx_id, gene_id in sorted(pairs.items()):
        fh.write(f"{tx_id}\t{gene_id}\n")

n_genes = len(set(pairs.values()))
print(f"{len(pairs)} transcritos -> {n_genes} genes unicos")

with open(out_summary, "w", newline="", encoding="utf-8") as fh:
    w = csv.writer(fh)
    w.writerow(["n_transcripts", "n_genes"])
    w.writerow([len(pairs), n_genes])
