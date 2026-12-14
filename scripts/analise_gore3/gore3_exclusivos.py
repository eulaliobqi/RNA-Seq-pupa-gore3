import pandas as pd, numpy as np, re
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests
B='D:/RNA-Seq-pupa/resultados/pupa_noite/'; A='D:/claude/interacao-rna-seq/dados/anotacao/'
O='D:/RNA-Seq-pupa/resultados/gore3_exclusivos/'
v=pd.read_csv(B+'08_figuras/venn_DE_vs_Control_genes.csv')
ex=v[(v.regiao=='GORE3')&v.conjunto.isin(['Induzidos','Reprimidos'])][['gene_id','conjunto']]
de=pd.read_csv(B+'06_de/deseq2/deseq2_GORE3_vs_Control_all.csv')
de=de.merge(ex,on='gene_id',how='left')
pf=pd.read_csv(A+'gene_to_pfam.csv'); go=pd.read_csv(A+'gene_to_go_curado.csv')
# nomes GO
names={};cur=None
for l in open(A+'go-basic.obo',encoding='utf8'):
    if l.startswith('id: GO:'):cur=l[4:].strip()
    elif l.startswith('name:') and cur:names[cur]=l[6:].strip();cur=None
go['nome']=go.go_id.map(names)
pfs=pf.groupby('gene_id').pfam_id.apply(lambda s:';'.join(sorted(set(s))))
gos=go.groupby('gene_id').nome.apply(lambda s:' | '.join(sorted(set(s.dropna()))))
de['pfam']=de.gene_id.map(pfs).fillna(''); de['go']=de.gene_id.map(gos).fillna('')
txt=(de.pfam+' '+de.go).str.lower()
cats={
'cuticula/quitina':r'chitin|cuticle|cuticul|insect_cuticle|chitin_bind',
'ecdise/hormonal':r'ecdyson|steroid hormone|nuclear receptor|hormone_recep|juvenile hormone|zf-c4|moulting|molting',
'mitocondria/fosf.oxidativa':r'mitochond|oxidative phosphorylation|respiratory chain|electron transport|atp synthase|cytochrome-c oxidase|nadh',
'ribossomo/traducao':r'ribosom|translation|trna|eukaryotic initiation',
'proteases/peptidases':r'peptidase|protease|proteolysis|trypsin|serine-type|trypsin_|\bpeptidase',
'inibidores de protease':r'inhibitor activity|kazal|serpin|kunitz|protease inhibitor',
'lipidios/metabolismo energetico':r'lipid|fatty acid|lipase|triglycer',
'carboidratos/glicosidases':r'glycosid|carbohydrate|amylase|sugar',
'deto/xenobioticos':r'p450|cytochrome p450|glutathione|udp-glucur|carboxylesterase|xenobiotic|abc_tran|abc2',
'imunidade':r'immun|defense response|antimicrobial|lysozyme|toll|peptidoglycan',
'cilio/microtubulo/motilidade':r'cilium|cilia|flagell|axonem|dynein|microtubule',
'ciclo celular/DNA':r'cell cycle|dna replication|mitotic|chromosome|dna repair',
'transcricao/cromatina':r'transcription|chromatin|zf-c2h2|histone',
'transporte':r'transmembrane transport|ion transport|transporter|channel',
'neuro/sinalizacao':r'synap|neuro|g protein|receptor signaling|gpcr|7tm',
'proteostase/UPR':r'unfolded protein|chaperone|proteasome|ubiquitin|endoplasmic reticulum',
}
def cl(t):
    h=[k for k,r in cats.items() if re.search(r,t)]
    return ';'.join(h) if h else 'sem_categoria'
de['categoria']=txt.map(cl)
de['anotado']=(de.pfam!='')|(de.go!='')
d=de[de.conjunto.notna()].sort_values('padj')
d.to_csv(O+'gore3_exclusivos_anotados.csv',index=False)
bg=de[de.padj.notna()]
rows=[]
for dirn in['Induzidos','Reprimidos']:
    s=d[d.conjunto==dirn]
    for k in cats:
        a=s.categoria.str.contains(re.escape(k)).sum(); b=len(s)-a
        c=bg.categoria.str.contains(re.escape(k)).sum()-a; e=len(bg)-len(s)-c
        r,p=fisher_exact([[a,b],[c,e]]); rows.append((dirn,k,a,len(s),round(100*a/len(s),1),round(r,2),p))
en=pd.DataFrame(rows,columns=['direcao','categoria','n','total','pct','OR','p'])
en['padj']=multipletests(en.p,method='fdr_bh')[1]
en.sort_values(['direcao','p']).to_csv(O+'categorias_enriquecimento.csv',index=False)
print(en.sort_values(['direcao','p']).to_string())
print(d.groupby('conjunto').anotado.mean(), d.groupby('conjunto').log2FoldChange.describe())
