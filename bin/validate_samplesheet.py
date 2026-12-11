#!/usr/bin/env python3
"""Valida a samplesheet ANTES de gastar computação.

Colunas obrigatórias: sample, fastq_1, fastq_2, condition, lote, include
- 'condition' = NA é aceito apenas para --until qc|align|quant (exploratório).
- Avisa sobre confundimento lote x condição e grupos com < 3 réplicas.
Escreve a samplesheet validada (apenas include==1) em --out.
"""
import argparse, csv, os, sys
from collections import defaultdict

REQ = ["sample", "fastq_1", "fastq_2", "condition", "lote", "include"]
ap = argparse.ArgumentParser()
ap.add_argument("--samplesheet", required=True)
ap.add_argument("--until", default="all")
ap.add_argument("--contrasts", default=None)
ap.add_argument("--out", default="samplesheet.valid.tsv")
ap.add_argument("--report", default="samplesheet_report.txt")
a = ap.parse_args()

need_design = a.until in ("de", "all")
errs, warns = [], []
with open(a.samplesheet, newline="") as fh:
    rd = csv.DictReader(fh, delimiter="\t")
    miss = [c for c in REQ if c not in (rd.fieldnames or [])]
    if miss:
        sys.exit(f"ERRO: colunas ausentes na samplesheet: {miss}")
    rows = [r for r in rd if r["include"].strip() == "1"]

ids = [r["sample"] for r in rows]
if len(ids) != len(set(ids)):
    errs.append("IDs de amostra duplicados")
for r in rows:
    for c in ("fastq_1", "fastq_2"):
        if not os.path.isfile(r[c]):
            errs.append(f"{r['sample']}: arquivo não encontrado: {r[c]}")
    if r["fastq_1"] == r["fastq_2"]:
        errs.append(f"{r['sample']}: fastq_1 == fastq_2")

conds = defaultdict(list)
lotes = defaultdict(set)
for r in rows:
    conds[r["condition"]].append(r["sample"])
    lotes[r["condition"]].add(r["lote"])
na = conds.get("NA", [])
if need_design and na:
    errs.append(f"condition='NA' em {len(na)} amostras ({', '.join(na)}); "
                "preencha o desenho experimental antes de --until de/all")
elif na:
    warns.append(f"{len(na)} amostras sem condition (ok para --until {a.until}): {', '.join(na)}")
for g, s in conds.items():
    if g != "NA" and len(s) < 3:
        warns.append(f"grupo '{g}' tem {len(s)} réplica(s) (<3): baixo poder / dispersão instável")
all_lotes = {r["lote"] for r in rows}
if len(all_lotes) > 1 and need_design:
    # lote totalmente confundido com condição: cada condição em um único lote exclusivo
    owner = defaultdict(set)
    for r in rows:
        owner[r["lote"]].add(r["condition"])
    if all(len(v) == 1 for v in owner.values()):
        errs.append("lote totalmente confundido com condição: efeito não recuperável")
    elif len(all_lotes) > 1:
        warns.append("mais de um lote: o modelo usará ~ lote + condition se for estimável")

if a.contrasts and need_design:
    cg = set(conds) - {"NA"}
    with open(a.contrasts, newline="") as fh:
        for c in csv.DictReader(fh, delimiter="\t"):
            for k in ("group_test", "group_ref"):
                if c[k] not in cg:
                    errs.append(f"contraste {c['contrast_id']}: grupo '{c[k]}' ausente na samplesheet")

lines = [f"amostras incluídas: {len(rows)}", f"grupos: { {g: len(s) for g, s in conds.items()} }",
         f"lotes: {sorted(all_lotes)}"] + [f"AVISO: {w}" for w in warns] + [f"ERRO: {e}" for e in errs]
open(a.report, "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
if errs:
    sys.exit(1)
with open(a.out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=REQ, delimiter="\t")
    w.writeheader()
    for r in rows:
        w.writerow({k: r[k] for k in REQ})
