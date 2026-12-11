#!/usr/bin/env python3
"""Resumo compacto de uma etapa já executada, para conferência (humana, Claude Code
ou modelo local). Só lê arquivos; não altera nada.
Uso: stage_report.py {qc|align|quant|de} [RESULTS_DIR]
"""
import csv, glob, json, os, sys

stage = sys.argv[1] if len(sys.argv) > 1 else sys.exit(__doc__)
R = sys.argv[2] if len(sys.argv) > 2 else os.path.expanduser("~/rna-seq-pupa/results")
flags = []

def sec(t): print(f"\n=== {t} ===")
def flag(m): flags.append(m); print(f"  [ATENÇÃO] {m}")

def qc():
    sec("fastp (antes -> depois)")
    print(f"{'amostra':<8}{'reads_antes':>13}{'reads_depois':>14}{'%mantido':>9}{'Q30_depois%':>12}{'dup%':>6}{'adapt%':>8}")
    for f in sorted(glob.glob(f"{R}/01_qc/fastp/*.fastp.json"), key=lambda x: int(os.path.basename(x).split('.')[0])):
        j = json.load(open(f)); b, a = j["summary"]["before_filtering"], j["summary"]["after_filtering"]
        keep = 100 * a["total_reads"] / b["total_reads"]
        ad = j.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0) / b["total_reads"] * 100
        dup = j.get("duplication", {}).get("rate", 0) * 100
        s = os.path.basename(f).split(".")[0]
        print(f"{s:<8}{b['total_reads']:>13,}{a['total_reads']:>14,}{keep:>9.1f}{a['q30_rate']*100:>12.1f}{dup:>6.1f}{ad:>8.1f}")
        if keep < 90: flag(f"{s}: só {keep:.1f}% das reads sobreviveram ao fastp")
        if a["q30_rate"] < 0.90: flag(f"{s}: Q30 < 90% após trimagem")
    sec("arquivos")
    print("  MultiQC:", "ok" if os.path.exists(f"{R}/01_qc/multiqc_report.html") else "AUSENTE")
    print("  samplesheet:", open(f"{R}/00_preflight/samplesheet_report.txt").read().strip().replace("\n", "\n    "))

def align():
    sec("STAR (Log.final.out)")
    print(f"{'amostra':<8}{'input':>13}{'unique%':>9}{'multi%':>8}{'curtas%':>9}{'mismatch%':>10}")
    for f in sorted(glob.glob(f"{R}/03_align/star/*.Log.final.out"), key=lambda x: int(os.path.basename(x).split('.')[0])):
        d = {}
        for ln in open(f):
            if "|" in ln: k, v = ln.split("|", 1); d[k.strip()] = v.strip()
        s = os.path.basename(f).split(".")[0]
        u = float(d["Uniquely mapped reads %"].rstrip("%")); m = float(d["% of reads mapped to multiple loci"].rstrip("%"))
        sh = float(d["% of reads unmapped: too short"].rstrip("%")); mm = float(d["Mismatch rate per base, %"].rstrip("%"))
        print(f"{s:<8}{int(d['Number of input reads']):>13,}{u:>9.1f}{m:>8.1f}{sh:>9.1f}{mm:>10.2f}")
        if u < 70: flag(f"{s}: unique {u:.1f}% < 70%")
    sec("strandedness")
    p = f"{R}/03_align/strandedness.csv"
    if os.path.exists(p):
        for r in csv.reader(open(p)): print("  ", ", ".join(r))
        print("  consenso:", open(f"{R}/03_align/salmon_libtype.txt").read().strip(), "(esperado ISR para TruSeq stranded)")
    else: flag("strandedness.csv ausente")

def quant():
    sec("Salmon")
    print(f"{'amostra':<8}{'%mapeado':>9}{'reads':>13}")
    for d in sorted(glob.glob(f"{R}/04_quant/salmon/*"), key=lambda x: int(os.path.basename(x))):
        mi = json.load(open(f"{d}/aux_info/meta_info.json")); pm = mi["percent_mapped"]
        s = os.path.basename(d); print(f"{s:<8}{pm:>9.1f}{mi['num_processed']:>13,}")
        if pm < 60: flag(f"{s}: Salmon mapeou só {pm:.1f}%")
    sec("featureCounts (Assigned%)")
    p = f"{R}/04_quant/featurecounts/gene_counts.txt.summary"
    if os.path.exists(p):
        rows = [l.rstrip("\n").split("\t") for l in open(p)]
        hdr = rows[0][1:]; tot = [0]*len(hdr); asg = [0]*len(hdr)
        for r in rows[1:]:
            for i, v in enumerate(r[1:]): tot[i] += int(v); asg[i] += int(v) if r[0] == "Assigned" else 0
        for h, a, t in zip(hdr, asg, tot):
            print(f"  {os.path.basename(h).split('.')[0]:<6} {100*a/t:5.1f}%")
            if 100*a/t < 55: flag(f"{h}: Assigned {100*a/t:.1f}% < 55%")
    sec("QC de amostra")
    p = f"{R}/05_qc_amostra/qc_amostra_summary.txt"
    print(open(p).read() if os.path.exists(p) else "  ausente")
    p = f"{R}/05_qc_amostra/pca_coords.csv"
    if os.path.exists(p):
        print("PCA (PC1, PC2):")
        for r in csv.DictReader(open(p)): print(f"  {r['sample']:<4} {r['condition']:<12} {r['lote']:<14} {float(r['PC1']):8.1f} {float(r['PC2']):8.1f}")

def de():
    for t, f in (("DESeq2", "06_de/deseq2/resumo_deseq2.csv"), ("concordância DESeq2×edgeR", "06_de/edger_check/concordancia_deseq2_edger.csv"),
                 ("goseq", "07_enriquecimento/goseq/resumo_goseq.csv"), ("fgsea", "07_enriquecimento/fgsea/resumo_fgsea.csv")):
        sec(t); p = f"{R}/{f}"
        print(open(p).read() if os.path.exists(p) else "  ausente")

{"qc": qc, "align": align, "quant": quant, "de": de}[stage]()
sec("RESUMO"); print(f"  {len(flags)} alerta(s)" + ("" if flags else " — nada fora dos limiares de referência"))
