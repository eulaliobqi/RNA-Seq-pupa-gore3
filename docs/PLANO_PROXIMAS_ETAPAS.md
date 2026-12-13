# Plano das próximas etapas de análise — pupa de *A. gemmatalis* (12/12/2026)

Base: resultados das etapas 1–3 (`artigo.md` §3.1–3.3), o projeto de apoio da lagarta
(`eulalio-pos-doc`: `artigo-final-pt.md`, `docs/05_lacunas_e_hipoteses.md`,
`nova-analise/PIPELINE_STATUS.md`) e busca na literatura (PubMed / Europe PMC, 12/12/2026).
**Nada aqui foi executado.** A etapa 4 (DE) só roda com o OK do usuário.

## 1. O que a literatura sustenta (e o que não achei)

Verificado no PubMed (PMID e DOI conferidos):

| Achado | Referência | Uso aqui |
|---|---|---|
| Intestino médio de *A. gemmatalis* sob SKTI e GORE-2 (RNA-seq): SKTI induz resposta compensatória (serino-proteases, antioxidantes, detoxificação); GORE-2 reprime proteases digestivas, com menos compensação | Júnior et al., *Arch Insect Biochem Physiol* 2026, PMID 42829974, doi:10.1002/arch.70223 | Hipótese de partida: compensação (SKTI) × falta de compensação (GORE) na lagarta. Perguntar se algo disso persiste na pupa |
| GORE3 em *S. frugiperda*: supressão inicial seguida de aumento compensatório de proteases; sobrevivência baixa, peso larval menor, desenvolvimento prolongado | Paulo et al., *ACS Omega* 2026, PMID 42626448, doi:10.1021/acsomega.6c06048 | Efeito sobre o tempo de desenvolvimento justifica olhar eixo hormonal/metamorfose |
| Transição larva→pupa em *H. armigera* (cérebro e corpo gorduroso): queda de hormônio juvenil (JHE, JHEH), autofagia e apoptose (caspases, catepsinas) crescentes | Gao et al., *BMC Genomics* 2022, PMID 35963998, doi:10.1186/s12864-022-08807-y | Lista a priori de genes de metamorfose |
| Ecdisona e remoção de tecidos larvais, incluindo o intestino médio, em *Drosophila* e lepidópteros | Xu et al., *Cell Death Differ* 2020, PMID 31745213, doi:10.1038/s41418-019-0456-9 | Intestino médio larval é degradado na pupa: a "proteólise digestiva" da pupa não é a da lagarta |
| Catepsina D, autofagia e apoptose no intestino médio durante a metamorfose de *H. armigera* | Di et al., *Autophagy* 2021, PMID 32324083, doi:10.1080/15548627.2020.1752497 | Catepsinas/caspases como conjunto a priori |
| Larva→pupa→adulto em *Plutella xylostella* (RNA-seq + proteoma): mudança grande de metabolismo energético e imunidade; serpina-15 | Zhang et al., *Genomics* 2022, PMID 35533967, doi:10.1016/j.ygeno.2022.110381 | Serpinas/imunidade como conjunto a priori |
| RNA-seq de *A. gemmatalis* sob Bt (cepas suscetível/resistente) | Pezenti et al., *Genomics* 2021, PMID 34022342, doi:10.1016/j.ygeno.2021.05.012 | Único transcriptoma de *A. gemmatalis* por RNA-seq fora do grupo; contexto |

**Lacuna declarada.** Não encontrei, em 4 consultas (PubMed e Europe PMC), nenhum trabalho que
meça o transcriptoma da **pupa** depois de a **larva** ter ingerido inibidor de protease. A busca foi
curta; vale uma varredura mais ampla (Scopus/WoS) antes de afirmar ineditismo na Introdução.

## 2. O que o projeto da lagarta ensina para esta análise

Resultados e armadilhas do `eulalio-pos-doc`, aplicáveis à pupa:

1. **Estatística oficial: Wald contra zero + LFC encolhido.** O teste contra limiar (`lfcThreshold=1`) derrubou a DE em até 24× no projeto antigo e foi revertido (17/09/2026). O pipeline da pupa já usa Wald + apeglm/ashr e guarda a estatística de Wald bruta (`stat`) para o fgsea (`bin/run_deseq2.R:46`). Manter.
2. **Conjuntos "exclusivos" são instáveis** (Jaccard 0,47–0,64 entre modelos; 19 em cada 20 genes "exclusivos do GORE3" não diferem do SKTI quando testados). Na pupa: reportar conjuntos totais e o **contraste direto GORE3 × SKTI** (já em `assets/contrasts.tsv`); não usar diagrama de Venn como achado.
3. **CAMERA sem correlação estimada não discrimina com n = 3** (2.879 categorias com o padrão; zero com a correlação estimada). Usar goseq + fgsea (já no pipeline); não incluir CAMERA.
4. **Análise de sensibilidade por réplica**, como a feita com ID-8 na lagarta (o contraste Benzamidina perdia 83 % das chamadas sem uma biblioteca).
5. **WGCNA com 12 amostras gerou só hipótese** (1 de 116 correlações módulo–tratamento sobreviveu). Não priorizar.
6. **Resultados da lagarta são do intestino médio; o tecido da pupa não está registrado** (ver seção 5). Se for corpo inteiro ou outro tecido, a comparação de magnitude entre estágios não é válida; só concordância de direção.

## 3. Pontos de atenção nos dados da pupa (QC da etapa 3)

- **Biblioteca 18 (GORE3)** afasta-se de 15 e 16 (Spearman 0,85–0,86; PC2 = +80,7) e o tecido de origem não está confirmado (na lagarta, ID-18 era "FatBody"). **Biblioteca 11 (SKTI)** afasta-se de 12 e 13 (0,94).
- **Lote** (`run2` = 7, 8, 13) não separa no PCA; entra como covariável só onde estimável (Benzamidine e SKTI).
- **Idade da pupa e janela de exposição não estão registradas** em nenhum arquivo. Metamorfose é um processo de tempo: pupas de idades diferentes dariam diferenças que parecem efeito do tratamento. Confirmar com o grupo antes de interpretar.

## 4. Proposta de etapas

### Etapa 4 — Expressão diferencial (`--until de`) — aguarda OK
1. Rodar como está desenhado: `~ lote + condition`, 4 contrastes, padj < 0,05 e |log2FC| ≥ 1, up/down separados, edgeR como verificação (Jaccard).
2. **Sensibilidade a réplica** (acrescentar ao pipeline, antes de rodar ou como script à parte): refazer GORE3×Control sem a biblioteca 18, SKTI×Control sem a 11, e comparar chamadas (Jaccard, correlação de log2FC); e `~ condition` sem lote como contraste de modelo.
3. Portão 4: `stage_report.py de` (checar posto do desenho, DE por contraste, Jaccard DESeq2×edgeR) e conferência humana de MA/vulcão antes de seguir.

### Etapa 5 — Enriquecimento (`--until all`), com 2 camadas
- **Exploratória (já no pipeline):** goseq + fgsea sobre GO curado (anotação eggNOG/InterPro da lagarta, mesmos `gene_id`).
- **Dirigida (conjuntos definidos antes de ver o resultado, poucos testes):**
  (a) família de tripsinas/serino-proteases (166 tripsinas curadas da lagarta, `eulalio-pos-doc/codigo/fase9_*`; reaproveitar pelos `gene_id`);
  (b) eixo hormonal/metamorfose (E93, Br-C, Kr-h1, EcR/USP, JHE, JHEH; os 6 genes de ecdisona de `genes-para-PCR/GENES DESENVOLVIMENTO.docx`);
  (c) autofagia/apoptose (Atg, caspases, catepsinas);
  (d) metabolismo de carboidrato e mitocondrial (o principal discriminador GORE3 × SKTI na lagarta, padj 2,1×10⁻²⁴);
  (e) estresse oxidativo/detoxificação (CAT, SOD, GST, POX; aumentados na lagarta por bioquímica).
  FDR por Benjamini–Hochberg dentro do conjunto de testes dirigidos.

### Etapa 6 — Ponte lagarta × pupa (nova, só após a 5)
- Para os genes comuns, correlação de log2FC (Spearman) e concordância de direção entre lagarta (`fase12_de_estrito/deseq2_M1_*_all.csv`) e pupa, por contraste. Declarar a diferença de tecido; sem comparação de magnitude.
- Pergunta central: a assinatura de custo metabólico do GORE3 (e a falta de compensação proteolítica) persiste na pupa, ou desaparece com a remodelação do intestino?

### Camadas opcionais (decidir depois de ver a DE)
- **Splicing (rMATS)**: na lagarta o splicing respondeu quase igual nos 3 tratamentos; só vale se a DE da pupa for pequena.
- **lncRNA**: reaproveitar a montagem StringTie/CPC2 da lagarta (3.016 candidatos) para quantificar na pupa, em vez de remontar.
- **Fatores de transcrição** (Pfam): barato, mesma anotação.
- **Fora de escopo:** WGCNA, camada estrutural/MD (já feita na lagarta), isoformas de tripsina (a lagarta não encontrou troca de isoforma dominante).

### Validação experimental
- O painel de 49 genes de RT-qPCR da lagarta (`nova-analise/genes-para-PCR/`) pode ser reaproveitado na pupa, escolhendo alvos a partir da DE desta etapa. Normalizadores: geNorm/NormFinder antes de fixar (RpL10Ab/RpL3/RpL4 são só candidatos).

## 5. Perguntas que dependem do grupo antes da etapa 4

1. Tecido analisado nas pupas (corpo inteiro?) e idade/estágio no momento da coleta.
2. Janela de exposição da larva ao inibidor (dose, duração, instar) e se a pupa foi exposta diretamente.
3. Tecido da biblioteca 18 (confirmar).
4. Fluxo celular/lane de `run1` e `run2` com a Macrogen (item 1 das pendências em `STATUS.md`).
