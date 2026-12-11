#!/usr/bin/env python3
"""Decide a strandedness da biblioteca a partir de featureCounts -s 0/1/2.

Para cada amostra: f2 = Assigned(-s2) / (Assigned(-s1)+Assigned(-s2)).
 f2 >= 0.8 -> reverse (-s 2, Salmon ISR; TruSeq stranded mRNA)
 f2 <= 0.2 -> forward (-s 1, Salmon ISF)
 caso contrário -> unstranded (-s 0, Salmon IU)
O consenso exige que todas as amostras concordem (a menos de --allow-mixed).
Uso: decide_strandedness.py --allow-mixed false  <*_s{0,1,2}.txt.summary>
"""
import argparse, collections, re, sys, csv

ap = argparse.ArgumentParser()
ap.add_argument("--allow-mixed", default="false")
ap.add_argument("summaries", nargs="+")
a = ap.parse_args()

assigned = collections.defaultdict(dict)
total = collections.defaultdict(dict)
for p in a.summaries:
    m = re.search(r"(.+)_s([012])\.txt\.summary$", p.split("/")[-1])
    if not m:
        continue
    s, st = m.group(1), int(m.group(2))
    with open(p) as fh:
        next(fh)
        tot = ass = 0
        for ln in fh:
            k, v = ln.rstrip("\n").split("\t")
            tot += int(v)
            if k == "Assigned":
                ass = int(v)
    assigned[s][st], total[s][st] = ass, tot

rows, calls = [], {}
for s in sorted(assigned):
    a1, a2 = assigned[s].get(1, 0), assigned[s].get(2, 0)
    f2 = a2 / (a1 + a2) if (a1 + a2) else float("nan")
    call = 2 if f2 >= 0.8 else 1 if f2 <= 0.2 else 0
    calls[s] = call
    tot = total[s].get(2, 1)
    rows.append([s] + [f"{100*assigned[s].get(k,0)/tot:.2f}" for k in (0, 1, 2)] + [f"{f2:.3f}", call])

with open("strandedness.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["sample", "pct_assigned_s0", "pct_assigned_s1", "pct_assigned_s2", "frac_reverse", "call"])
    w.writerows(rows)

vals = set(calls.values())
if len(vals) > 1 and a.allow_mixed.lower() != "true":
    sys.exit(f"ERRO: amostras discordam na strandedness: {calls}. Inspecione strandedness.csv")
code = collections.Counter(calls.values()).most_common(1)[0][0]
lib = {2: "ISR", 1: "ISF", 0: "IU"}[code]
open("strand_code.txt", "w").write(f"{code}\n")
open("salmon_libtype.txt", "w").write(f"{lib}\n")
print(f"Strandedness consenso: -s {code} (Salmon {lib}); amostras: {len(calls)}")
