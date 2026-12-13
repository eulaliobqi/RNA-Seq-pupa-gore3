#!/usr/bin/env python3
"""P9 — combina a classe de sobreposição do gffcompare (u=intergênico,
x=antisense — a classe i/intrônica fica de fora, mesmo critério do
projeto antigo: pré-mRNA não processado é indistinguível de lncRNA
intrônico real só com RNA-seq de corpo total) com o veredito do CPC2
(potencial codificante) para produzir o conjunto final de candidatos a
lncRNA, classificados por tipo.

Simplificação declarada frente ao projeto antigo: o filtro de homologia
proteica (diamond blastx vs SwissProt) não roda aqui — dependia de um
banco de outro projeto (~/Gland-saliv-cigarrinha/data-good/
uniprot_sprot.dmnd), fora do escopo de reuso desta reconstrução. CPC2
sozinho (ORF, Fickett, ponto isoelétrico — modelo independente de
espécie, justificativa já documentada no projeto antigo) permanece como
o filtro de potencial codificante; ensemble com CNCI fica como melhoria
futura documentada (mesmo espírito da lacuna do LeafCutter em P6).
"""
import argparse
import csv


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tmap", required=True)
    ap.add_argument("--cpc2_out", required=True)
    ap.add_argument("--out_csv", required=True)
    ap.add_argument("--out_ids", required=True)
    opt = ap.parse_args()

    classe = {}
    with open(opt.tmap, encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            classe[row["qry_id"]] = dict(
                class_code=row["class_code"], n_exons=int(row["num_exons"]),
                tpm=float(row["TPM"]), length=int(row["len"]))

    linhas = []
    n_cod, n_ncod = 0, 0
    with open(opt.cpc2_out, encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            tid = row["#ID"].split()[0]
            if tid not in classe:
                continue
            if row["label"] == "coding":
                n_cod += 1
                continue
            n_ncod += 1
            c = classe[tid]
            linhas.append(dict(
                transcript_id=tid, class_code=c["class_code"],
                tipo="intergenico" if c["class_code"] == "u" else "antisense",
                n_exons=c["n_exons"], comprimento=c["length"], tpm_merge=c["tpm"],
                orf_aa=row.get("peptide_length", ""),
                fickett=row.get("Fickett_score", ""),
                coding_prob=row.get("coding_probability", "")))

    linhas.sort(key=lambda d: -d["tpm_merge"])
    with open(opt.out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(linhas[0].keys()) if linhas else
                            ["transcript_id", "class_code", "tipo", "n_exons",
                             "comprimento", "tpm_merge", "orf_aa", "fickett", "coding_prob"])
        w.writeheader()
        w.writerows(linhas)

    with open(opt.out_ids, "w", encoding="utf-8") as f:
        f.write("\n".join(d["transcript_id"] for d in linhas) + "\n")

    multi = sum(1 for d in linhas if d["n_exons"] > 1)
    print(f"CPC2: {n_ncod} não-codificantes, {n_cod} codificantes")
    print(f"CONJUNTO FINAL: {len(linhas)} candidatos a lncRNA")
    tipos = {}
    for d in linhas:
        tipos[d["tipo"]] = tipos.get(d["tipo"], 0) + 1
    print(f"por tipo: {tipos}")
    if linhas:
        print(f"multiexônicos: {multi} ({100*multi/len(linhas):.1f}%)")


if __name__ == "__main__":
    main()
