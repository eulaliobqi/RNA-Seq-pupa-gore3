import pandas as pd, numpy as np
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests
B='D:/RNA-Seq-pupa/resultados/pupa_noite/'; A='D:/claude/interacao-rna-seq/dados/anotacao/'
O='D:/RNA-Seq-pupa/resultados/gore3_exclusivos/'
nm={};ns={};cur=None
for l in open(A+'go-basic.obo',encoding='utf8'):
    if l.startswith('id: GO:'):cur=l[4:].strip()
    elif cur and l.startswith('name:'):nm[cur]=l[6:].strip()
    elif cur and l.startswith('namespace:'):ns[cur]=l[11:].strip();cur=None
v=pd.read_csv(B+'08_figuras/venn_DE_vs_Control_genes.csv')
ex=v[(v.regiao=='GORE3')&v.conjunto.isin(['Induzidos','Reprimidos'])]
de=pd.read_csv(B+'06_de/deseq2/deseq2_GORE3_vs_Control_all.csv')
bg=set(de.dropna(subset=['padj']).gene_id)
go=pd.read_csv(A+'gene_to_go_curado.csv'); go=go[go.gene_id.isin(bg)]
term2g=go.groupby('go_id').gene_id.apply(set)
term2g=term2g[term2g.map(len).between(10,500)]
N=len(bg); rows=[]
for dirn in['Induzidos','Reprimidos']:
    S=set(ex[ex.conjunto==dirn].gene_id)&bg
    for t,g in term2g.items():
        k=len(g&S)
        if k<3: continue
        p=hypergeom.sf(k-1,N,len(g),len(S))
        rows.append((dirn,t,nm.get(t,''),ns.get(t,'')[:2],k,len(g),len(S),k/len(S)/(len(g)/N),p))
r=pd.DataFrame(rows,columns=['direcao','go_id','termo','onto','n','tam_termo','n_set','razao','p'])
r['padj']=r.groupby('direcao').p.transform(lambda s:multipletests(s,method='fdr_bh')[1])
r=r.sort_values(['direcao','padj']); r.to_csv(O+'go_ora_exclusivos_GORE3.csv',index=False)
for d,s in r[r.padj<0.05].groupby('direcao'):
    print(d,'termos padj<0.05:',len(s)); print(s.head(15)[['go_id','termo','onto','n','tam_termo','razao','padj']].to_string(index=False))
# fgsea: especificidade do GORE3
f={c:pd.read_csv(B+f'07_enriquecimento/fgsea/fgsea_{c}_vs_Control.csv').set_index('pathway') for c in['GORE3','Benzamidine','SKTI']}
g=f['GORE3'][f['GORE3'].padj<0.05].copy()
exall=set(ex.gene_id)
g['termo']=g.index.map(nm); g['onto']=g.index.map(ns)
g['NES_Benz']=f['Benzamidine'].NES.reindex(g.index); g['padj_Benz']=f['Benzamidine'].padj.reindex(g.index)
g['NES_SKTI']=f['SKTI'].NES.reindex(g.index); g['padj_SKTI']=f['SKTI'].padj.reindex(g.index)
g['frac_borda_exclusiva']=g.leadingEdge.map(lambda s:np.mean([x in exall for x in s.split(';')]))
g['especifico']=(g.padj_Benz.fillna(1)>=0.05)&(g.padj_SKTI.fillna(1)>=0.05)
g['sinal']=np.where(g.NES>0,'+','-')
g.drop(columns='leadingEdge').sort_values('padj').to_csv(O+'fgsea_GORE3_especificidade.csv')
print('\nfgsea GORE3 sig:',len(g),'| especificos:',g.especifico.sum())
print(g.groupby(['sinal','especifico']).size())
for s in['+','-']:
    x=g[(g.sinal==s)&g.especifico].sort_values('padj').head(12)
    print('\nespecificos',s); print(x[['termo','onto','NES','size','frac_borda_exclusiva','padj']].round(3).to_string())
