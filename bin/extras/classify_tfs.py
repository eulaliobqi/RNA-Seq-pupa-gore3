#!/usr/bin/env python3
"""[portado de nova-analise/bin/classify_tfs.py (lagarta); contrastes e matriz de expressão parametrizados para a pupa]
P9 — classificação de fatores de transcrição por domínio de ligação a
DNA (DBD). AnimalTFDB4/InsectTFDB (o critério originalmente planejado)
estão atrás de um WAF que bloqueia download programático (confirmado
pelo projeto antigo) — rota equivalente e verificável: um gene é TF se
carrega um domínio Pfam/InterPro que o mapeamento oficial do EBI
(pfam2go/interpro2go, Mitchell et al. 2015, arquivos públicos versionados)
associa a GO:0003700 (atividade de fator de transcrição de ligação a DNA)
ou a qualquer descendente dele no grafo GO — mesmo critério (presença de
DBD) que os dois bancos usam, sem depender de um arquivo não-programático.
Testa depleção/enriquecimento (Fisher BILATERAL — o sinal mais forte já
documentado neste organismo é depleção de TF entre induzidos, não excesso)
separado por up/down por contraste, com controle por nulo pareado por
decil de expressão média (guarda contra o confundidor "TF é tipicamente
menos expresso").
"""
import argparse
import csv
import random
import re
import sys
from collections import Counter, defaultdict

from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

GO_RE = re.compile(r"GO:\d{7}")


def read_go_descendants(path):
    return {l.strip() for l in open(path, encoding="utf-8") if l.strip()}


def parse_x2go(path, gos_tf, prefix):
    dbd = {}
    with open(path, encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("!"):
                continue
            try:
                left, right = line.rsplit(";", 1)
                go = right.strip()
                if go not in gos_tf:
                    continue
                ident = left.split(">")[0].strip()
                acc, name = ident.replace(prefix, "").split(" ", 1)
                dbd[acc.strip()] = name.strip()
            except ValueError:
                continue
    return dbd


def load_protein_to_gene(path):
    protein_to_gene = {}
    with open(path, encoding="utf-8") as fh:
        next(fh)
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) >= 2:
                protein_to_gene[cols[1]] = cols[0]
    return protein_to_gene


def scan_interproscan(path, protein_to_gene, pfam_dbd, ipr_dbd):
    """Um passe pelo TSV do InterProScan6: para cada gene, junta os
    accessions Pfam/InterPro vistos em qualquer linha da proteína."""
    gene_pfam = defaultdict(set)
    gene_ipr = defaultdict(set)
    genes_com_anotacao = set()
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 12:
                continue
            protein_id, analysis, sig_acc, ipr_acc = cols[0], cols[3], cols[4], cols[11]
            gene_id = protein_to_gene.get(protein_id)
            if not gene_id:
                continue
            genes_com_anotacao.add(gene_id)
            if analysis.lower() == "pfam" and sig_acc:
                gene_pfam[gene_id].add(sig_acc)
            if ipr_acc and ipr_acc != "-":
                gene_ipr[gene_id].add(ipr_acc)

    tfs, familia = {}, {}
    for gene_id in genes_com_anotacao:
        pfam_hits = [a for a in gene_pfam.get(gene_id, ()) if a in pfam_dbd]
        ipr_hits = [a for a in gene_ipr.get(gene_id, ()) if a in ipr_dbd]
        if pfam_hits or ipr_hits:
            tfs[gene_id] = dict(pfam=pfam_hits, interpro=ipr_hits)
            familia[gene_id] = pfam_dbd[pfam_hits[0]] if pfam_hits else ipr_dbd[ipr_hits[0]]
    return tfs, familia, genes_com_anotacao


def read_set(path):
    with open(path, encoding="utf-8") as f:
        return {l.strip() for l in f if l.strip()}


def mean_expression(counts_csv):
    """Expressão média por gene (matriz gene x amostra, 1ª coluna = gene_id).
    Só a ORDEM importa para o pareamento por decil."""
    expr = {}
    with open(counts_csv, encoding="utf-8") as f:
        next(f)
        for line in f:
            cols = line.rstrip("\n").split(",")
            vals = [float(x) for x in cols[1:]]
            expr[cols[0].strip('"')] = sum(vals) / max(len(vals), 1)
    return expr


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--go_tf_descendants", required=True)
    ap.add_argument("--pfam2go", required=True)
    ap.add_argument("--interpro2go", required=True)
    ap.add_argument("--gene_to_protein", required=True)
    ap.add_argument("--interproscan_tsv", required=True)
    ap.add_argument("--sets_dir", required=True)
    ap.add_argument("--counts_csv", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--contrasts", nargs="+", required=True, help="ids de contraste (sets_dir/<id>_up.txt e _down.txt)")
    opt = ap.parse_args()

    gos_tf = read_go_descendants(opt.go_tf_descendants)
    print(f"termos GO de atividade de TF (GO:0003700 + descendentes): {len(gos_tf)}")

    pfam_dbd = parse_x2go(opt.pfam2go, gos_tf, "Pfam:")
    ipr_dbd = parse_x2go(opt.interpro2go, gos_tf, "InterPro:")
    print(f"domínios DBD mapeados pelo EBI: Pfam={len(pfam_dbd)} InterPro={len(ipr_dbd)}")

    protein_to_gene = load_protein_to_gene(opt.gene_to_protein)
    tfs, familia, genes_anotados = scan_interproscan(opt.interproscan_tsv, protein_to_gene, pfam_dbd, ipr_dbd)
    print(f"genes com anotação InterProScan: {len(genes_anotados)}")
    print(f"classificados como TF por domínio: {len(tfs)} ({100*len(tfs)/max(len(genes_anotados),1):.1f}%)")

    universo = read_set(f"{opt.sets_dir}/UNIVERSO.txt")
    n_tf_univ = len(set(tfs) & universo)
    n_univ = len(universo)
    print(f"\nTFs no universo ({n_univ} genes): {n_tf_univ} ({100*n_tf_univ/n_univ:.1f}%)")

    with open(f"{opt.outdir}/tf_universo.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["gene_id", "familia", "pfam", "interpro"])
        for g in sorted(set(tfs) & universo):
            w.writerow([g, familia.get(g, ""), ";".join(tfs[g]["pfam"]), ";".join(tfs[g]["interpro"])])

    # ---- census por família ----
    fam_count = Counter(familia[g] for g in tfs if g in universo)
    with open(f"{opt.outdir}/censo_familias_tf.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["familia", "n_genes"])
        for fam, n in fam_count.most_common():
            w.writerow([fam, n])

    # ---- Fisher bilateral por conjunto (up/down por contraste) ----
    linhas, pvals = [], []
    conjuntos = {}
    for contraste in opt.contrasts:
        for direcao in ["up", "down"]:
            nome = f"{contraste}_{direcao}"
            genes = read_set(f"{opt.sets_dir}/{nome}.txt") & universo
            if not genes:
                continue
            conjuntos[nome] = genes
            k = len(set(tfs) & genes)
            esperado = len(genes) * n_tf_univ / n_univ
            tab = [[k, len(genes) - k], [n_tf_univ - k, (n_univ - len(genes)) - (n_tf_univ - k)]]
            _, p_bi = fisher_exact(tab, alternative="two-sided")
            direcao_efeito = "depletado" if k < esperado else "super-representado"
            linhas.append(dict(conjunto=nome, n_genes=len(genes), n_tf=k,
                                esperado=round(esperado, 1),
                                razao_obs_esp=round(k / esperado, 2) if esperado else None,
                                direcao=direcao_efeito, p_bilateral=p_bi))
            pvals.append(p_bi)

    if pvals:
        padj = multipletests(pvals, method="fdr_bh")[1]
        for l, q in zip(linhas, padj):
            l["padj"] = q

    with open(f"{opt.outdir}/tf_por_conjunto.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(linhas[0].keys()) if linhas else
                            ["conjunto", "n_genes", "n_tf", "esperado", "razao_obs_esp", "direcao", "p_bilateral", "padj"])
        w.writeheader()
        w.writerows(linhas)

    print("\nTFs por conjunto (Fisher bilateral, FDR<0,05 marcado com *):")
    for l in linhas:
        marca = "*" if l["padj"] < 0.05 else " "
        print(f"  {l['conjunto']:20s} n={l['n_genes']:5d} tf={l['n_tf']:4d} "
              f"esp={l['esperado']:7.1f} razao={l['razao_obs_esp']:.2f} "
              f"padj={l['padj']:.3g}{marca} {l['direcao'] if l['padj']<0.05 else ''}")

    # ---- controle: nulo pareado por decil de expressão ----
    expr = mean_expression(opt.counts_csv)
    univ_ord = sorted([g for g in universo if g in expr], key=lambda g: expr[g])
    n_dec = 10
    tam_dec = max(len(univ_ord) // n_dec, 1)
    decil = {g: min(i // tam_dec, n_dec - 1) for i, g in enumerate(univ_ord)}
    por_decil = defaultdict(list)
    for g, d in decil.items():
        por_decil[d].append(g)

    random.seed(42)
    controle = []
    for l in linhas:
        if l["padj"] >= 0.05:
            continue
        genes = [g for g in conjuntos[l["conjunto"]] if g in decil]
        perfil = Counter(decil[g] for g in genes)
        obs = l["n_tf"]
        nulos = []
        for _ in range(2000):
            amostra = []
            for d, k in perfil.items():
                pool = por_decil[d]
                amostra.extend(random.sample(pool, min(k, len(pool))))
            nulos.append(sum(1 for g in amostra if g in tfs))
        media = sum(nulos) / len(nulos)
        p_emp = (sum(1 for x in nulos if x <= obs) / len(nulos) if obs <= media
                 else sum(1 for x in nulos if x >= obs) / len(nulos))
        controle.append(dict(conjunto=l["conjunto"], tf_obs=obs, nulo_expr_media=round(media, 1),
                              p_empirico_expr=p_emp))

    if controle:
        with open(f"{opt.outdir}/tf_controle_nulo_expressao.csv", "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(controle[0].keys()))
            w.writeheader()
            w.writerows(controle)
        print("\nControle (nulo pareado por decil de expressão, 2000 reamostragens):")
        for c in controle:
            marca = "*" if c["p_empirico_expr"] < 0.05 else " "
            print(f"  {c['conjunto']:20s} obs={c['tf_obs']:4d} nulo_media={c['nulo_expr_media']:7.1f} "
                  f"p_emp={c['p_empirico_expr']:.4f}{marca}")


if __name__ == "__main__":
    sys.exit(main())
