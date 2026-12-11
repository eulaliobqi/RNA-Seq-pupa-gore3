#!/usr/bin/env python3
"""Extrai tabelas tidy (TSV) por etapa a partir de results/ (só leitura).
Uso: stage_tables.py {qc|align|quant} RESULTS_DIR OUT_DIR SAMPLESHEET
"""
import csv, glob, json, os, sys

stage, R, out, ssheet = sys.argv[1:5]
os.makedirs(out, exist_ok=True)
meta = {r["sample"]: r for r in csv.DictReader(open(ssheet), delimiter="\t") if r["include"] == "1"}
order = sorted(meta, key=int)

def w(name, header, rows):
    with open(f"{out}/{name}", "w", newline="") as fh:
        wr = csv.writer(fh, delimiter="\t"); wr.writerow(header); wr.writerows(rows)

def base(s): return [s, meta[s]["condition"], meta[s]["lote"]]
H = ["sample", "condition", "lote"]

if stage == "qc":
    rows = []
    for s in order:
        j = json.load(open(f"{R}/01_qc/fastp/{s}.fastp.json"))
        b, a = j["summary"]["before_filtering"], j["summary"]["after_filtering"]
        rows.append(base(s) + [b["total_reads"], a["total_reads"], b["q30_rate"]*100, a["q30_rate"]*100,
            a["gc_content"]*100, j.get("duplication", {}).get("rate", 0)*100,
            100*j.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0)/b["total_reads"],
            100*j.get("polyx_trimming", {}).get("total_polyx_trimmed_reads", 0)/b["total_reads"]])
    w("qc_fastp.tsv", H + ["reads_before", "reads_after", "q30_before", "q30_after", "gc_after", "dup_pct", "adapter_pct", "polyx_pct"], rows)
elif stage == "align":
    rows = []
    for s in order:
        d = {}
        for ln in open(f"{R}/03_align/star/{s}.Log.final.out"):
            if "|" in ln: k, v = ln.split("|", 1); d[k.strip()] = v.strip().rstrip("%")
        g = lambda k: float(d[k])
        rows.append(base(s) + [int(d["Number of input reads"]), g("Uniquely mapped reads %"),
            g("% of reads mapped to multiple loci"), g("% of reads mapped to too many loci"),
            g("% of reads unmapped: too short"), g("% of reads unmapped: other"), g("Mismatch rate per base, %"),
            g("Number of splices: Total") / int(d["Number of input reads"])])
    w("align_star.tsv", H + ["input_reads", "unique_pct", "multi_pct", "too_many_pct", "unmapped_short_pct", "unmapped_other_pct", "mismatch_pct", "splices_per_read"], rows)
    p = f"{R}/03_align/strandedness.csv"
    if os.path.exists(p):
        rd = list(csv.DictReader(open(p)))
        w("align_strandedness.tsv", H + ["pct_s0", "pct_s1", "pct_s2", "frac_reverse", "call"],
          [base(r["sample"]) + [r["pct_assigned_s0"], r["pct_assigned_s1"], r["pct_assigned_s2"], r["frac_reverse"], r["call"]] for r in rd])
elif stage == "quant":
    rows = []
    for s in order:
        mi = json.load(open(f"{R}/04_quant/salmon/{s}/aux_info/meta_info.json"))
        rows.append(base(s) + [mi["num_processed"], mi["percent_mapped"]])
    w("quant_salmon.tsv", H + ["reads", "pct_mapped"], rows)
    p = f"{R}/04_quant/featurecounts/gene_counts.txt.summary"
    if os.path.exists(p):
        L = [l.rstrip("\n").split("\t") for l in open(p)]
        names = [os.path.basename(h).split(".")[0] for h in L[0][1:]]
        tot = [0]*len(names); asg = [0]*len(names)
        for r in L[1:]:
            for i, v in enumerate(r[1:]):
                tot[i] += int(v); asg[i] += int(v) if r[0] == "Assigned" else 0
        w("quant_featurecounts.tsv", H + ["assigned_pct"], [base(n) + [100*a/t] for n, a, t in zip(names, asg, tot)])
print("tabelas em", out)
