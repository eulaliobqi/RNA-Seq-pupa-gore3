#!/usr/bin/env python3
"""P6 — cruza eventos de splicing significativos (rMATS + MAJIQ) com a
lista de DE de P5, usando o universo CORRETO de genes expressos/testados
(o mesmo denominador da DE, ~11.112 pós-filtro rowSums>20) — não o total
de genes anotados (15.773), erro já documentado no projeto antigo que
inflava a significância em 2-5 ordens de grandeza.
"""
import argparse
import sys

import pandas as pd
from scipy.stats import hypergeom


def genes_rmats_sig(path, fdr=0.05, inc_level_diff=0.1):
    try:
        df = pd.read_csv(path, sep="\t")
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return set()
    if "FDR" not in df.columns or "IncLevelDifference" not in df.columns:
        return set()
    sig = df[(df["FDR"] < fdr) & (df["IncLevelDifference"].abs() >= inc_level_diff)]
    if "GeneID" in sig.columns:
        return set(sig["GeneID"].astype(str).str.strip('"'))
    return set()


def genes_majiq_sig(path, prob=0.95, dpsi=0.2):
    try:
        df = pd.read_csv(path, sep="\t", comment="#")
    except (FileNotFoundError, pd.errors.EmptyDataError):
        return set()
    prob_cols = [c for c in df.columns if "probability" in c.lower() and "changing" in c.lower()]
    dpsi_cols = [c for c in df.columns if c.lower() in ("mean_dpsi_per_lsv", "median_dpsi_per_lsv")]
    gene_col = "gene_id" if "gene_id" in df.columns else None
    if not prob_cols or not gene_col:
        return set()
    prob_col = prob_cols[0]
    sig = df[df[prob_col].astype(float) >= prob]
    if dpsi_cols:
        sig = sig[sig[dpsi_cols[0]].astype(float).abs() >= dpsi]
    return set(sig[gene_col].astype(str))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--contraste", required=True)
    ap.add_argument("--rmats_dir", required=True, help="diretório com os *.MATS.JC.txt do rMATS")
    ap.add_argument("--majiq_tsv", required=True)
    ap.add_argument("--de_up_csv", required=True)
    ap.add_argument("--de_down_csv", required=True)
    ap.add_argument("--universo_n", type=int, required=True,
                     help="nº de genes testados na DE (P5), universo correto")
    ap.add_argument("--out_csv", required=True)
    opt = ap.parse_args()

    rmats_genes = set()
    for event_type in ["SE", "A5SS", "A3SS", "MXE", "RI"]:
        rmats_genes |= genes_rmats_sig(f"{opt.rmats_dir}/{event_type}.MATS.JC.txt")

    majiq_genes = genes_majiq_sig(opt.majiq_tsv)
    splicing_genes = rmats_genes | majiq_genes

    de_up = set(pd.read_csv(opt.de_up_csv)["gene_id"].astype(str)) if _has_rows(opt.de_up_csv) else set()
    de_down = set(pd.read_csv(opt.de_down_csv)["gene_id"].astype(str)) if _has_rows(opt.de_down_csv) else set()
    de_genes = de_up | de_down

    linhas = []
    for rotulo, de_set in [("up", de_up), ("down", de_down), ("up+down", de_genes)]:
        overlap = splicing_genes & de_set
        # hipergeométrico: P(X >= overlap) com universo = genes testados na DE
        M = opt.universo_n
        n = min(len(splicing_genes), M)
        k = min(len(de_set), M)
        x = len(overlap)
        pval = hypergeom.sf(x - 1, M, n, k) if M > 0 and n > 0 and k > 0 else float("nan")
        linhas.append(dict(
            contraste=opt.contraste, regulacao=rotulo,
            n_splicing_genes=len(splicing_genes), n_de=len(de_set),
            overlap=x, universo=M, pvalor_hipergeometrico=pval
        ))

    pd.DataFrame(linhas).to_csv(opt.out_csv, index=False)
    print(f"rMATS genes com evento sig.: {len(rmats_genes)}")
    print(f"MAJIQ genes com evento sig.: {len(majiq_genes)}")
    print(f"União (splicing_genes): {len(splicing_genes)}")
    for l in linhas:
        print(f"  {l['regulacao']}: overlap={l['overlap']}/{l['n_de']} DE, "
              f"universo={l['universo']}, p={l['pvalor_hipergeometrico']:.3e}"
              if l['pvalor_hipergeometrico'] == l['pvalor_hipergeometrico'] else
              f"  {l['regulacao']}: sem dados suficientes")


def _has_rows(path):
    try:
        return len(pd.read_csv(path)) > 0
    except Exception:
        return False


if __name__ == "__main__":
    sys.exit(main())
