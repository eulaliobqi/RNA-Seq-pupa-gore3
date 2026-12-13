#!/usr/bin/env python3
"""Gera o universo e os conjuntos up/down por contraste a partir de
deseq2_<contraste>_all.csv (saida de bin/run_deseq2.R).
Universo = genes que passaram o filtro de baixa expressao (linhas de *_all.csv),
o mesmo denominador da DE."""
import argparse, os
import pandas as pd

ap = argparse.ArgumentParser()
ap.add_argument("--deseq2_dir", required=True)
ap.add_argument("--contrasts", required=True, help="assets/contrasts.tsv")
ap.add_argument("--outdir", required=True)
o = ap.parse_args()
os.makedirs(o.outdir, exist_ok=True)
ct = pd.read_csv(o.contrasts, sep="\t")
univ = None
for cid in ct["contrast_id"]:
    d = pd.read_csv(f"{o.deseq2_dir}/deseq2_{cid}_all.csv")
    g = set(d["gene_id"].astype(str))
    univ = g if univ is None else (univ | g)
    for reg in ("up", "down"):
        s = d.loc[d["regulation"] == reg, "gene_id"].astype(str)
        open(f"{o.outdir}/{cid}_{reg}.txt", "w").write("\n".join(s) + ("\n" if len(s) else ""))
        print(f"{cid} {reg}: {len(s)}")
open(f"{o.outdir}/UNIVERSO.txt", "w").write("\n".join(sorted(univ)) + "\n")
print("universo:", len(univ))
