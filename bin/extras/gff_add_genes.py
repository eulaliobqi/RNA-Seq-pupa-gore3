#!/usr/bin/env python3
"""Acrescenta linhas 'gene' ao GFF3 do gffread (que so emite transcript/exon/CDS a partir de GTF),
ligando cada transcript ao gene via Parent. O MAJIQ exige a hierarquia gene > mRNA > exon.
Uso: gff_add_genes.py entrada.gff3 saida.gff3"""
import sys, re
from collections import OrderedDict
src, dst = sys.argv[1], sys.argv[2]
genes = OrderedDict(); lines = []
for l in open(src):
    if l.startswith("#") or not l.strip(): continue
    f = l.rstrip("\n").split("\t")
    if f[2] == "transcript":
        a = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
        gid = a.get("geneID") or a["ID"]
        g = genes.setdefault(gid, [f[0], f[6], int(f[3]), int(f[4])])
        g[2] = min(g[2], int(f[3])); g[3] = max(g[3], int(f[4]))
        f[2] = "mRNA"; f[8] = f"{f[8]};Parent={gid}"
    lines.append(f)
with open(dst, "w") as o:
    o.write("##gff-version 3\n")
    for gid, (c, s, a, b) in genes.items():
        o.write(f"{c}\tGnomon\tgene\t{a}\t{b}\t.\t{s}\t.\tID={gid};Name={gid}\n")
    for f in lines: o.write("\t".join(f) + "\n")
print(f"{len(genes)} genes, {len(lines)} linhas")
