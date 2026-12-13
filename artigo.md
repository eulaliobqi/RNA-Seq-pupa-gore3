# Transcriptoma de pupas de *Anticarsia gemmatalis* sob inibidores de tripsina (benzamidina, SKTI, GORE3)

> **Documento vivo.** Escrito junto com a análise: cada etapa do pipeline só entra em *Resultados* depois de executada **e conferida**. Seções marcadas ⏳ ainda não têm dado. Números vêm de `results/` no servidor e das tabelas em `figuras/*/tabelas/`; nenhum valor é preenchido de memória.
>
> Última atualização: 12/12/2026 · Pipeline v0.1.0 · Estado: etapas 1 (QC), 2 (alinhamento) e 3 (quantificação) concluídas; etapa 4 (expressão diferencial) aguarda liberação.

| Etapa | `--until` | Estado | Figuras |
|---|---|---|---|
| 1. QC e trimagem | `qc` | ✅ concluída (11/12/2026) | `figuras/01_qc/` |
| 2. Alinhamento e strandedness | `align` | ✅ concluída (11/12/2026) | `figuras/02_alinhamento/` |
| 3. Quantificação e QC de amostra | `quant` | ✅ concluída (12/12/2026) | `figuras/03_quantificacao/` |
| 4. Expressão diferencial | `de` | ⏳ | `figuras/04_de/` |
| 5. Enriquecimento e figuras finais | `all` | ⏳ | `figuras/05_enriquecimento/` |

---

## Resumo

⏳ Escrever após a etapa 4.

## 1. Introdução

⏳ A redigir. Pontos a cobrir (a fundamentar com literatura, ainda não pesquisada para este texto): *A. gemmatalis* como praga da soja; inibidores de tripsina (benzamidina, SKTI e a molécula GORE3) e seu efeito sobre a fisiologia do inseto; por que a fase de pupa; relação com o transcriptoma de lagarta do mesmo grupo (mesmo genoma, anotação e estatística).

## 2. Métodos

### 2.1 Material biológico e sequenciamento
Doze bibliotecas de RNA-Seq de pupas, quatro grupos de três réplicas biológicas: **Control** (bibliotecas 2, 3, 4), **Benzamidine** (6, 7, 8), **SKTI** (11, 12, 13) e **GORE3** (15, 16, 18). As bibliotecas foram preparadas com TruSeq Stranded mRNA e sequenciadas em Illumina, leituras pareadas de 151 pb, pela Macrogen (pedido HN00292444). A entrega ocorreu em duas partes: 09/11/2026 (bibliotecas 2, 3, 4, 6, 11, 12, 15, 16, 18; `run1`) e 12/11/2026 (7, 8, 13; `run2`, bibliotecas que reprovaram no primeiro controle de qualidade e foram aprovadas na reanálise). A integridade dos 24 arquivos FASTQ (45,37 GB) foi conferida contra as somas md5 fornecidas pela Macrogen (24/24 corretas).

> *A completar:* origem/tratamento dos insetos, tecido (pupa inteira?), extração de RNA, RIN (a Macrogen reportou RIN de 7,8 a 9,5 nas amostras aprovadas do controle de qualidade do RNA).

### 2.2 Desenho experimental e covariáveis
Contrastes pré-definidos (`assets/contrasts.tsv`): Benzamidine, SKTI e GORE3 contra Control, e GORE3 contra SKTI. A corrida de sequenciamento (`lote`) entra no modelo como covariável técnica. **O lote é parcialmente confundido com o tratamento**: `run2` contém apenas as bibliotecas 7, 8 (Benzamidine) e 13 (SKTI); Control e GORE3 estão inteiramente em `run1`. O efeito de lote só é, portanto, estimável a partir de Benzamidine e SKTI.

### 2.3 Controle de qualidade e trimagem (etapa 1)
Qualidade das leituras brutas: FastQC. Remoção de adaptadores (detecção automática para leituras pareadas), filtragem por qualidade (Phred ≥ 20 nas bases qualificadas) e comprimento mínimo de 50 pb: fastp 1.0.1 (`--detect_adapter_for_pe --trim_poly_g`; o JSON do fastp 1.0.1 não reporta a fração de leituras com poly-G, então essa métrica não é avaliada). Relatórios agregados com MultiQC.

### 2.4 Genoma e anotação
Montagem e anotação NCBI RefSeq `GCF_050436995.1` (ilAntGemm2), as mesmas do transcriptoma de lagarta. O GFF3 foi convertido em GTF (gffread) e as linhas de transcritos sem `gene_id` (genes "LOC" sem mRNA intermediário) tiveram o `gene_id` corrigido. Para as pupas foram reaproveitados o GTF corrigido, o índice STAR e o índice Salmon já construídos para a lagarta (mesmo genoma, leituras de 151 pb).

### 2.5 Alinhamento (etapa 2)
STAR 2.7.11b em modo *2-pass* (`--twopassMode Basic`), índice com `--sjdbOverhang 150`, saída ordenada por coordenada.

### 2.6 Strandedness
Determinada **empiricamente**: featureCounts (`-p --countReadPairs`) com `-s 0`, `-s 1` e `-s 2` em todas as amostras. Para cada amostra, a fração de leituras atribuídas em `-s 2` entre `-s 1` e `-s 2` define a chamada (≥ 0,8 reverse; ≤ 0,2 forward; caso contrário, não-estrandado). O pipeline exige consenso entre as 12 amostras e interrompe se houver divergência. Esperado para TruSeq Stranded mRNA: reverse (Salmon `ISR`).

### 2.7 Quantificação (etapa 3)
Salmon 1.10.3 com *selective alignment* (`--validateMappings`), índice *decoy-aware* (genoma completo como decoy, `--keepDuplicates`), correção de viés de GC e de sequência (`--gcBias --seqBias`). Estimativas de transcrito agregadas a gene com tximport (offset de comprimento médio por amostra para o DESeq2; contagens *length-scaled TPM* para a checagem com edgeR). featureCounts em paralelo, apenas como verificação cruzada gene × transcrito.

### 2.8 QC de amostra (etapa 3)
Antes de qualquer teste: PCA (transformação estabilizadora de variância, 500 genes mais variáveis), mapa de distâncias entre amostras e distância de Cook máxima por amostra. Nenhuma amostra é removida automaticamente; remoção exigiria justificativa técnica registrada.

### 2.9 Expressão diferencial (etapa 4)
DESeq2 sobre as contagens do tximport. Filtro de baixa expressão: ≥ 10 contagens em pelo menos *n* amostras (*n* = tamanho do menor grupo). Modelo `~ lote + condition` quando estimável (verificação de posto da matriz de desenho; caso contrário `~ condition`, com aviso). Teste de Wald contra zero; LFC encolhido (apeglm para coeficientes; ashr para o contraste GORE3 × SKTI, que não é coeficiente do modelo). Genes diferencialmente expressos: padj < 0,05 e |log2FC| ≥ 1, sempre reportados separados em *up* e *down*. Como checagem de robustez, edgeR quasi-likelihood sobre contagens *length-scaled*, com concordância (índice de Jaccard) entre os dois conjuntos.

### 2.10 Enriquecimento funcional (etapa 5)
GO a partir da anotação eggNOG-mapper + InterProScan do proteoma da lagarta (mesmos `gene_id`), com termos obsoletos removidos (GO.db). **goseq** (ORA com correção de viés de comprimento; universo = genes testados no contraste; up e down separados; termos entre 10 e 500 genes, termos-raiz excluídos) e **fgsea** (GSEA sobre o ranking completo pela estatística de Wald). FDR de Benjamini–Hochberg.

### 2.11 Reprodutibilidade
Nextflow (26.04.6, sintaxe estrita), ambientes micromamba com versões fixadas (`envs/`), sementes fixas, `sessionInfo()` e relatórios de execução salvos em `results/pipeline_info/`. Execução em etapas, cada uma conferida antes da seguinte (`docs/ETAPAS.md`). Código: <https://github.com/eulaliobqi/RNA-Seq-pupa-gore3>.

## 3. Resultados

### 3.1 Qualidade das leituras e trimagem ✅

Os 12 pares de FASTQ foram processados sem falhas (26 tarefas, 8 min 18 s). Após a trimagem restaram de **44,0 M** (biblioteca 13) a **65,0 M** (biblioteca 18) leituras (R1+R2) por amostra, e o fastp reteve **98,2–99,0 %** das leituras de entrada; as contagens de entrada coincidem com as do relatório da Macrogen. A qualidade foi alta: **Q30 de 93,4–95,4 % antes e 94,8–96,2 % depois** da trimagem (Fig. 1, 2).

Três observações que seguem para as etapas seguintes (descritivas, sem interpretação causal):

- **Efeito de corrida visível na qualidade base a base.** As bibliotecas de `run2` (7, 8, 13) têm Q30 maior (95,2–95,4 % antes; 96,2 % depois) que as de `run1` (93,4–94,2 % antes; 94,8–95,1 % depois), e menor fração de leituras com adaptador removido (20,5–29,0 % contra 28,7–40,7 % em `run1`). Isso confirma que o lote é uma covariável técnica real e reforça a necessidade de checá-lo no PCA (etapa 3).
- **Duplicação estimada variável**, de 19,9 % (biblioteca 18) a 48,9 % (biblioteca 7); as mais altas são as duas bibliotecas Benzamidine 6 (47,8 %) e 7 (48,9 %), de corridas diferentes. A taxa do fastp é uma estimativa e não separa duplicação por PCR de alta expressão; não é critério de exclusão.
- **GC por grupo.** O GC após trimagem variou de 47,0 % a 51,9 %: GORE3 tem os menores valores (47,0–48,1 %), os demais grupos ficam entre 49,0 % e 51,9 %. As três réplicas de GORE3 são todas de `run1`, então a diferença não pode ser separada do efeito de corrida com estes dados. Pode refletir composição transcricional distinta; será revisitada após o alinhamento.

**Figura 1.** Leituras por biblioteca antes e depois do fastp (`figuras/01_qc/fig_qc1_reads.png`).
**Figura 2.** Métricas de qualidade por biblioteca: Q30, duplicação, adaptadores e GC (`figuras/01_qc/fig_qc2_metricas.png`).
Relatório completo: `figuras/01_qc/multiqc_report.html`.

**Decisão do portão 1:** todas as 12 bibliotecas passam nos limiares de referência (≥ 90 % de leituras retidas; Q30 ≥ 90 %). *Conferência humana do MultiQC: ⏳ pendente.*

### 3.2 Alinhamento e strandedness ✅

As 12 bibliotecas foram alinhadas ao genoma com o STAR (2-pass). Cada biblioteca tem de **22,0 M** (biblioteca 13) a **32,5 M** (biblioteca 18) pares de leituras de entrada. O mapeamento foi homogêneo: **86,1–91,1 % de leituras com alinhamento único**, 2,0–3,2 % em múltiplos loci e 6,0–9,2 % não mapeadas por serem curtas demais; a taxa de erro por base ficou em 1,07–1,32 % (Fig. 3). Os menores valores de alinhamento único são das bibliotecas 18 (86,1 %) e 12 (86,3 %), que são também as de maior fração de leituras curtas (9,2 % e 7,4 %); nenhuma amostra se afasta das demais, e as bibliotecas de `run2` (7, 8, 13: 87,5–89,6 %) ficam dentro da faixa de `run1`.

**Strandedness.** Em todas as 12 bibliotecas a esmagadora maioria das leituras atribuídas a genes está na orientação reversa: **98,9–99,3 %** das atribuídas em `-s 1` ou `-s 2` caem em `-s 2`, e apenas 0,6–1,0 % das leituras são atribuídas na orientação direta. O consenso é **reverse (Salmon `ISR`)**, o esperado para TruSeq Stranded mRNA, e não houve divergência entre amostras (Fig. 4). Nessa orientação, 84,8–91,0 % das leituras alinhadas são atribuídas a genes (featureCounts, apenas como teste de fita; a quantificação final vem do Salmon, etapa 3).

**Figura 3.** Composição do mapeamento STAR por biblioteca (`figuras/02_alinhamento/fig_align1_mapeamento.png`).
**Figura 4.** Fração de leituras na orientação reversa por biblioteca, com os limiares 0,2 e 0,8 (`figuras/02_alinhamento/fig_align2_strandedness.png`).

**Execução.** Três amostras (4, 13 e 16) tiveram o processo do STAR interrompido ao menos cinco vezes no total (SIGILL na 4; SIGSEGV na 16, três vezes; a 13 também falhou, tipo de sinal não registrado) e foram repetidas automaticamente até concluir, sem alteração de parâmetros ou de dados de entrada. As falhas pareceram aleatórias (todas concluíram em nova tentativa; o FASTQ trimado da 16 passou na checagem de integridade). O servidor tem uma CPU Intel Core i9-14900KF, modelo com instabilidade de hardware conhecida; **a causa não foi confirmada**. Como verificação, os 12 BAMs passaram em `samtools quickcheck` e `flagstat`, e o STAR foi reexecutado com os mesmos comandos e FASTQ trimados nas amostras 4, 13, 16 (as que haviam falhado) e 2 (controle): os registros de alinhamento (corpo do BAM, md5), o `SJ.out.tab` e o `Log.final.out` foram idênticos aos originais. Na etapa 3 o alinhamento foi refeito nas 12 amostras (seção 3.3) e os 12 BAMs novos também foram idênticos aos verificados.

**Decisão do portão 2:** todas as amostras passam (alinhamento único ≥ 70 %; consenso ISR). Etapa 3 liberada.

### 3.3 Quantificação e QC de amostra ✅

**Quantificação.** O Salmon quantificou as 12 bibliotecas contra o transcriptoma do genoma de referência, com **87,0–91,2 %** dos fragmentos mapeados (biblioteca 13 a menor, 3 a maior; 22,0 M a 32,5 M fragmentos por biblioteca). Os valores de `run2` (7, 8, 13: 87,0–89,6 %) ficam dentro da faixa de `run1`. Como verificação cruzada, o featureCounts atribuiu **84,8–90,9 %** das leituras alinhadas a genes (Fig. 5, 6). Agregado a gene com o tximport, a matriz tem **15.773 genes**; 14.353 têm ao menos uma contagem em alguma amostra e **12.208** têm ≥ 10 contagens em pelo menos três amostras (aproximação do filtro da seção 2.9). Cada biblioteca detecta de 12.259 (biblioteca 3) a 13.106 (biblioteca 15) genes com contagem > 0. As contagens gene a gene de Salmon (tximport) e featureCounts concordam bem em cada amostra (correlação de Pearson de log2(contagem + 1) de 0,948 a 0,972).

**QC de amostra.** Nenhuma amostra foi removida. No PCA sobre os 500 genes mais variáveis (VST, sem uso do desenho), as réplicas agrupam por tratamento (Fig. 7, 8):

- **PC1** separa Control (−83,6 a −80,4) de Benzamidine (+68,4 a +74,6); SKTI e GORE3 ocupam posições intermediárias. A correlação de Spearman entre amostras (VST de todos os genes) é alta em Benzamidine (0,982–0,985), em SKTI 12 e 13 (0,984), em Control 2 e 3 (0,957) e em GORE3 15 e 16 (0,963).
- **Biblioteca 18 (GORE3)** é a que mais se afasta do próprio grupo: PC2 = +80,7 contra +47,6 e +54,3 de 15 e 16, e correlação de 0,849 e 0,864 com elas (0,87 com as bibliotecas 2, 12 e 13). **Biblioteca 11 (SKTI)** também fica distante de 12 e 13 (0,936 e 0,939; PC1 = +17,1 contra −35,5 e −40,0). Essas duas observações são descritivas: o tecido de origem da biblioteca 18 ainda não foi confirmado (seção 5, item 3) e não há, até aqui, justificativa técnica para excluí-las.
- **Lote.** As bibliotecas de `run2` não formam grupo à parte: Benzamidine 7 e 8 (`run2`) correlacionam 0,982–0,985 com a 6 (`run1`), e SKTI 13 (`run2`) 0,984 com a 12 (`run1`). Com estes dados o efeito de corrida é pequeno frente ao de tratamento, mas só é estimável a partir de Benzamidine e SKTI (seção 2.2).
- **Distância de Cook máxima** por amostra: 48,3 (biblioteca 6) a 297,2 (biblioteca 3); 297,0 na 4. Não há limiar de referência calibrado para estes dados; os valores servem para comparar as amostras entre si e serão reavaliados no DESeq2 (etapa 4).

**Figura 5.** Fragmentos mapeados e % mapeada no Salmon por biblioteca (`figuras/03_quantificacao/fig_quant1_salmon.png`).
**Figura 6.** Fração de leituras atribuídas a genes no featureCounts (`figuras/03_quantificacao/fig_quant2_featurecounts.png`).
**Figura 7.** PCA das 12 bibliotecas, coloridas por tratamento e com símbolo por lote (`figuras/03_quantificacao/pca_amostras.png`).
**Figura 8.** Mapa de distâncias entre amostras (`figuras/03_quantificacao/distancia_amostras.png`).

**Execução.** A etapa 3 foi executada em 12/12/2026 (1 h 50 min). O `-resume` não reaproveitou o cache do fastp (causa não identificada), de modo que fastp e STAR foram refeitos nas 12 amostras. Quatro tarefas falharam e foram repetidas automaticamente: o fastp encerrou com SIGSEGV (código 139) nas bibliotecas 11, 12, 16 e 4 e concluiu na nova tentativa; as falhas aleatórias, portanto, não são exclusivas do STAR, o que reforça a suspeita de instabilidade da máquina (seção 3.2). Os 12 BAMs resultantes são idênticos (corpo, md5) aos verificados na etapa 2.

**Decisão do portão 3:** `stage_report.py quant` não emitiu alertas. *Conferência humana das figuras: ⏳ pendente.* A etapa 4 (expressão diferencial) só segue com liberação explícita.
### 3.4 Expressão diferencial ⏳
### 3.5 Enriquecimento funcional ⏳

## 4. Discussão

⏳ Após a etapa 5.

## 5. Limitações e decisões abertas

1. **Lote parcialmente confundido** com o tratamento (seção 2.2); a correção depende de Benzamidine e SKTI. Confirmar com a Macrogen flow cell/lane de cada entrega.
2. **n = 3 por grupo**: poder limitado; por isso a checagem com um segundo motor (edgeR) e o uso de GSEA sobre o ranking completo.
3. **Biblioteca 18** estava como "FatBody" no transcriptoma de lagarta e aqui é GORE3; confirmar o tecido de origem.
4. **Anotação funcional emprestada da lagarta** (mesmo genoma): cobertura GO/KO limitada à de um inseto não-modelo.
5. **Fora do escopo desta versão:** splicing diferencial, coexpressão (WGCNA, instável com 12 amostras), lncRNA e fatores de transcrição.
6. **Estabilidade do servidor:** ao menos cinco falhas do STAR na etapa 2, em três amostras (seção 3.2), e quatro falhas do fastp na etapa 3 (seção 3.3). Todas concluíram em nova tentativa e a reprodutibilidade dos BAMs foi verificada (seções 3.2 e 3.3); a causa segue não confirmada.
7. Limiares de QC do `stage_report.py` são valores de referência do autor do pipeline, ainda não calibrados com estes dados.

## Referências

Só trabalhos cuja existência foi verificada no PubMed. Para decoy-aware (Salmon), fgsea e covariável de lote no DESeq2 não houve referência verificada nesta busca: citar direto das fontes.

1. Patro R, et al. Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods* 2017. PMID 28263959. doi:10.1038/nmeth.4197
2. Soneson C, Love MI, Robinson MD. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Res* 2015. PMID 26925227. doi:10.12688/f1000research.7563.2
3. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol* 2014. PMID 25516281. doi:10.1186/s13059-014-0550-8
4. Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences (apeglm). *Bioinformatics* 2019. PMID 30395178. doi:10.1093/bioinformatics/bty895
5. Young MD, et al. Gene ontology analysis for RNA-seq: accounting for selection bias (goseq). *Genome Biol* 2010. PMID 20132535. doi:10.1186/gb-2010-11-2-r14
6. Cantalapiedra CP, et al. eggNOG-mapper v2. *Mol Biol Evol* 2021. PMID 34597405. doi:10.1093/molbev/msab293
7. Ewels PA, et al. The nf-core framework for community-curated bioinformatics pipelines. *Nat Biotechnol* 2020. PMID 32055031. doi:10.1038/s41587-020-0439-x
8. Sayols S, et al. dupRadar: a Bioconductor package for the assessment of PCR artifacts in RNA-Seq data. *BMC Bioinformatics* 2016. PMID 27769170. doi:10.1186/s12859-016-1276-2

## Registro de alterações

| Data | Mudança |
|---|---|
| 11/12/2026 | Criação; Métodos completos; Resultados 3.1 (QC) com figuras 1–2. |
| 11/12/2026 | Resultados 3.2 (alinhamento e strandedness), figuras 3–4; registro das falhas do STAR. |
| 12/12/2026 | Resultados 3.3 (quantificação e QC de amostra), figuras 5–8; verificação de reprodutibilidade dos BAMs na seção 3.2. |
