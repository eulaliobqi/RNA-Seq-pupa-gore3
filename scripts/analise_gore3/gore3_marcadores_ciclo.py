import pandas as pd, numpy as np, re
B='D:/RNA-Seq-pupa/resultados/pupa_noite/'; A='D:/claude/interacao-rna-seq/dados/anotacao/'
O='D:/RNA-Seq-pupa/resultados/gore3_exclusivos/'
c={k:pd.read_csv(B+f'06_de/deseq2/deseq2_{k}_vs_Control_all.csv').set_index('gene_id') for k in['GORE3','Benzamidine','SKTI']}
go=pd.read_csv(A+'gene_to_go_curado.csv')
# 1) marcadores por simbolo
pat=r'^gene-(PCNA|Mcm\d+|Cdk\d|CycE|CycA|CycB\d?|CycD|Cdc\d+\w*|stg|Orc\d|Rfc\d|Pol[ad]\w*|Ligase?\w*|Rrm\d|Dup|Gem|Claspin|Top2|Aur[AB]|polo|Plk\w*|Ki-67|Rad\d+\w*|Brca\d|Atr|Atm|Chk\d|mei-41|tefu|lok|p53|Msh\d|Mlh\d|Ercc\d|Xrcc\d|Parp|Ku\d+|Fen1|Rpa\d?|E2f\d?|Dp|Rbf\d?|Dacapo|dap|fzr|Cks\w*|Esco|SMC\d|Cap-\w+)$'
ids=[g for g in c['GORE3'].index if re.match(pat,g,re.I)]
t=pd.DataFrame({'GORE3_lfc':c['GORE3'].loc[ids].log2FoldChange,'GORE3_padj':c['GORE3'].loc[ids].padj,
 'Benz_lfc':c['Benzamidine'].reindex(ids).log2FoldChange,'SKTI_lfc':c['SKTI'].reindex(ids).log2FoldChange,'baseMean':c['GORE3'].loc[ids].baseMean})
print(len(ids)); print(t.sort_values('GORE3_lfc',ascending=False).round(3).to_string())
t.to_csv(O+'marcadores_simbolo.csv')
# 2) conjuntos GO inteiros: distribuicao de lfc e fracao up
bg=c['GORE3'].dropna(subset=['padj'])
sets={'DNA replication GO:0006260':'GO:0006260','mitotic cell cycle process GO:1903047':'GO:1903047','DNA repair GO:0006281':'GO:0006281','chromosome segregation GO:0007059':'GO:0007059','DNA damage response GO:0006974':'GO:0006974','mito translation GO:0032543':'GO:0032543'}
ex=pd.read_csv(O+'gore3_exclusivos_anotados.csv').gene_id
rows=[]
for n,t_ in sets.items():
    g=set(go[go.go_id==t_].gene_id)&set(bg.index); s=bg.loc[list(g)]
    rows.append((n,len(g),(s.padj<.05).mean().round(2),((s.padj<.05)&(s.log2FoldChange>0)).sum(),((s.padj<.05)&(s.log2FoldChange<0)).sum(),(s.log2FoldChange>0).mean().round(2),s.log2FoldChange.median().round(2),len(set(g)&set(ex)),
      c['Benzamidine'].reindex(list(g)).log2FoldChange.median().round(2),c['SKTI'].reindex(list(g)).log2FoldChange.median().round(2)))
r=pd.DataFrame(rows,columns=['conjunto','n','frac_sig','up_sig','down_sig','frac_lfc>0','lfc_mediano','n_exclusivos','lfc_med_Benz','lfc_med_SKTI']);print(r.to_string(index=False));r.to_csv(O+'conjuntos_ciclo_reparo.csv',index=False)
# 3) por biblioteca: z-score do VST (mediana do conjunto), por gene entre as 12 bibliotecas
v=pd.read_csv(B+'06_de/deseq2/vst_model.csv',index_col=0)
rows={}
for n,t_ in [('replicacao DNA','GO:0006260'),('ciclo mitotico','GO:1903047'),('reparo DNA','GO:0006281'),('trad. mito','GO:0032543')]:
    g=list(set(go[go.go_id==t_].gene_id)&set(v.index)); x=v.loc[g]
    z=x.sub(x.mean(axis=1),axis=0).div(x.std(axis=1)+1e-9,axis=0)
    rows[n]=z.median()
zz=pd.DataFrame(rows).round(2).T
print(zz.to_string()); zz.to_csv(O+'z_mediano_por_biblioteca.csv')
