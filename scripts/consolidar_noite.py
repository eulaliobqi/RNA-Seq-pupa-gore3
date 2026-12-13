#!/usr/bin/env python3
"""Consolida em results/RESUMO_NOITE.md o que a orquestracao noturna produziu. So le arquivos;
cada secao e independente (falta de arquivo vira 'ausente', nao erro)."""
import glob, os, re
import pandas as pd
RES = os.path.expanduser("~/rna-seq-pupa/results"); LOG = os.path.expanduser("~/rna-seq-pupa/logs")
L = []
def sec(t): L.append(f"\n## {t}\n")
def tab(df, n=20):
    L.append(df.head(n).to_markdown(index=False) if hasattr(df, "to_markdown") else df.head(n).to_string(index=False))
def rd(p, **k):
    try: return pd.read_csv(p, **k)
    except Exception: return None
L.append("# Resumo da execucao noturna (gerado automaticamente)\n")
sec("Status das pistas"); L.append("```\n" + (open(f"{LOG}/noite_status.log").read() if os.path.exists(f"{LOG}/noite_status.log") else "ausente") + "```")
sec("DE (DESeq2)"); d = rd(f"{RES}/06_de/deseq2/resumo_deseq2.csv"); tab(d) if d is not None else L.append("ausente")
sec("DESeq2 x edgeR"); 
for f in glob.glob(f"{RES}/06_de/edger_check/*.csv")[:6]:
    x = rd(f); L.append(f"`{os.path.basename(f)}`"); (tab(x, 8) if x is not None else None)
sec("Sensibilidade por replica / modelo"); d = rd(f"{RES}/09_extras/sensibilidade/sensibilidade_de.csv"); tab(d, 40) if d is not None else L.append("ausente")
sec("Enriquecimento (goseq, FDR<0,05, 5 melhores por arquivo)")
for f in sorted(glob.glob(f"{RES}/07_enriquecimento/goseq/*.csv"))[:16]:
    x = rd(f)
    if x is None or "padj" not in x: continue
    s = x[x["padj"] < 0.05]; L.append(f"- `{os.path.basename(f)}`: {len(s)} termos")
    for _, r in s.head(5).iterrows(): L.append(f"    - {r.get('term', r.get('category'))} (padj={r['padj']:.2g})")
sec("Fatores de transcricao"); d = rd(f"{RES}/09_extras/tf/tf_por_conjunto.csv"); tab(d) if d is not None else L.append("ausente")
sec("lncRNA"); 
for f, t in [("lncrna_final.csv", "candidatos finais"), ("lncrna_de/resumo_lncrna_de.csv", "DE de lncRNA")]:
    x = rd(f"{RES}/09_extras/lncrna/{f}")
    if x is None: L.append(f"{t}: ausente")
    elif "tipo" in x: L.append(f"{t}: {len(x)} (por tipo: {x['tipo'].value_counts().to_dict()})")
    else: tab(x)
sec("WGCNA"); d = rd(f"{RES}/09_extras/wgcna/resumo_wgcna.csv"); tab(d) if d is not None else L.append("ausente")
sec("Splicing x DE")
for f in sorted(glob.glob(f"{RES}/09_extras/splicing/cross_reference/*.csv")):
    x = rd(f)
    if x is not None: L.append(f"`{os.path.basename(f)}`"); tab(x)
open(f"{RES}/RESUMO_NOITE.md", "w", encoding="utf-8").write("\n".join(L) + "\n")
print("ok")
