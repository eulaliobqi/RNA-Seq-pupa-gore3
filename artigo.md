# Transcriptoma de pupas de *Anticarsia gemmatalis* sob inibidores de tripsina (benzamidina, SKTI, GORE3)

> **Documento vivo.** Escrito junto com a análise: cada etapa do pipeline só entra em *Resultados* depois de executada **e conferida**. Seções marcadas ⏳ ainda não têm dado. Números vêm de `results/` no servidor e das tabelas em `figuras/*/tabelas/`; nenhum valor é preenchido de memória.
>
> Última atualização: 13/12/2026 · Pipeline v0.1.0 · Estado: etapas 1–5 e camadas complementares (sensibilidade, fatores de transcrição, WGCNA, lncRNA, splicing) executadas; Resultados 3.4–3.11 escritos. Faltam Resumo, Introdução, Discussão e a conferência humana das figuras.

| Etapa | `--until` | Estado | Figuras |
|---|---|---|---|
| 1. QC e trimagem | `qc` | ✅ concluída (11/12/2026) | `figuras/01_qc/` |
| 2. Alinhamento e strandedness | `align` | ✅ concluída (11/12/2026) | `figuras/02_alinhamento/` |
| 3. Quantificação e QC de amostra | `quant` | ✅ concluída (12/12/2026) | `figuras/03_quantificacao/` |
| 4. Expressão diferencial | `de` | ✅ executada (12/12/2026) | `figuras/04_de/` |
| 5. Enriquecimento e figuras finais | `all` | ✅ executada (12/12/2026) | `figuras/05_enriquecimento/` |
| Camadas complementares | `scripts/run_extras.sh` | ✅ executadas (12–13/12/2026) | `figuras/06_extras/` |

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

### 2.12 Sensibilidade da DE
Para medir a dependência dos resultados de uma réplica ou do modelo, a DE foi refeita (DESeq2, mesmo filtro de baixa expressão) em quatro cenários: completo (`~ lote + condition`), sem a biblioteca 18, sem a biblioteca 11 e sem o termo de lote (`~ condition`). Nesses cenários a lista de DE usa padj < 0,05 e |log2FC| ≥ 1 com o **log2FC não encolhido** (simplificação declarada: serve para comparar cenários entre si e não substitui a DE oficial da seção 2.9, por isso as contagens diferem das da seção 3.4). Para cada contraste reporta-se a fração dos genes DE do cenário completo que se mantém, o índice de Jaccard e a correlação dos log2FC.

### 2.13 Fatores de transcrição
Um gene é classificado como fator de transcrição (TF) se carrega um domínio Pfam/InterPro (InterProScan do proteoma representativo) associado, pelos mapeamentos pfam2go/interpro2go do EBI, a GO:0003700 (atividade de TF de ligação a DNA) ou a um descendente. Para cada conjunto de DE (up e down separados) testou-se depleção ou enriquecimento de TFs por Fisher bilateral (universo = genes testados), com correção BH entre os conjuntos e um controle por nulo pareado por decil de expressão média.

### 2.14 Coexpressão (WGCNA)
VST (`blind = FALSE`, com o offset de comprimento do tximport) dos genes com soma de contagens ≥ 10; efeito de lote removido da VST (`limma::removeBatchEffect`) preservando o tratamento. Rede *signed* (`TOMType = signed`), `minModuleSize` = 30, `mergeCutHeight` = 0,25, *soft power* escolhido por topologia livre de escala (alvo R² ≥ 0,80). Correlação de Pearson entre o autogene de cada módulo e o indicador de cada tratamento, com p de Student e correção BH sobre todos os pares módulo × tratamento. Enriquecimento de GO (ORA, `clusterProfiler::enricher`; BH; mínimo de 5 genes por termo; universo = genes da rede com anotação GO, 10.642) para os módulos com associação significativa (padj < 0,05) a algum grupo, usando a mesma anotação GO curada do enriquecimento da seção 2.10. Os nomes dos termos GO foram resolvidos com o `go-basic.obo` (release 26/07/2026). **Com 12 amostras a rede é exploratória.**

### 2.15 lncRNA
Montagem guiada por referência por biblioteca com StringTie (`--rf`) sobre os BAMs do STAR, união com `stringtie --merge`, comparação com a anotação (gffcompare) e seleção das classes `u` (intergênico) e `x` (antisense) com ≥ 200 nt; a classe intrônica `i` foi excluída por não ser distinguível de pré-mRNA em RNA-Seq de corpo total. Potencial codificante: CPC2. **Simplificação:** não houve filtro adicional de homologia proteica. Quantificação com StringTie `-e -B` e `prepDE.py`; DE com DESeq2 (mesmo desenho, LFC encolhido, padj < 0,05 e |log2FC| ≥ 1, filtro de soma de contagens).

### 2.16 Splicing diferencial
**rMATS** 4.3.0 (`-t paired`, `--readLength 151 --variable-read-length`, `--libType fr-firststrand`) e **MAJIQ** (build com `--strandness REVERSE`; `psi-coverage` e `deltapsi`) por contraste, ambos sobre os BAMs do STAR 2-pass (o transcriptoma de lagarta usou subjunc; a diferença de alinhador deve ser considerada ao comparar os dois). Para o MAJIQ o GFF3 foi gerado a partir do GTF corrigido (gffread) e as linhas `gene` foram acrescentadas por script (`bin/extras/gff_add_genes.py`). Evento significativo: rMATS com FDR < 0,05 e |ΔPSI| ≥ 0,1 (SE, A5SS, A3SS, MXE e RI, contagem de junções); MAJIQ com probabilidade de mudança ≥ 0,95 e |ΔPSI| ≥ 0,2. Os conjuntos de genes foram unidos e cruzados com os genes DE (up e down separados) por teste hipergeométrico unilateral de sobre-representação; o universo é o conjunto de genes da tabela da DE (12.207 linhas, inclusive 147 com padj indefinido; a DE em si testou 12.060).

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
### 3.4 Expressão diferencial ✅

O DESeq2 testou **12.060 genes** (modelo `~ lote + condition`; o lote foi estimável porque `run2` tem Benzamidine e SKTI). Os genes DE (padj < 0,05 e |log2FC| ≥ 1) foram:

| Contraste | DE | Up | Down | Jaccard com edgeR |
|---|---:|---:|---:|---:|
| Benzamidine vs Control | 4.071 | 2.111 | 1.960 | 0,835 |
| SKTI vs Control | 2.511 | 1.303 | 1.208 | 0,669 |
| GORE3 vs Control | 4.712 | 2.153 | 2.559 | 0,893 |
| GORE3 vs SKTI | 3.186 | 1.080 | 2.106 | 0,783 |

O edgeR (quasi-likelihood) recuperou boa parte dos mesmos genes (interseção de 3.595, 1.833, 4.492 e 2.859 genes, na ordem da tabela); a concordância é a menor no SKTI vs Control, o contraste que também é o menos estável na sensibilidade (seção 3.7). Os genes mais significativos por padj do teste de Wald foram, no GORE3 vs Control, *MnM* (log2FC −3,0), *clu* (−2,9), LOC142974289 (−4,7), LOC142972971 (−9,7) e *bent* (−4,8), todos reprimidos; no GORE3 vs SKTI, *MnM*, *bent*, LOC142972971, LOC142974289 e *CPR23* (−7,4); na Benzamidine, LOC142980730 (+13,1), LOC142974267 (+7,4) e *sm* (+2,8) induzidos e *clu* e *MnM* reprimidos; no SKTI, LOC142975449 (−4,8), LOC142983130 (+6,9) e *vkg* (−3,4). (Nomes de genes são os do RefSeq; os "LOC" não têm símbolo.)

**Figura 9.** Vulcões por contraste (`figuras/04_de/volcano_*.png`). **Figura 10.** Heatmaps dos 50 genes mais significativos por contraste (`figuras/04_de/heatmap_top50_*.png`). Tabelas: `figuras/04_de/tabelas/`.

### 3.5 Enriquecimento funcional ✅

O goseq (6.401 termos testados por conjunto) encontrou termos significativos (FDR < 0,05) em todos os conjuntos: Benzamidine 165 (up) e 361 (down), GORE3 vs Control 473 e 582, GORE3 vs SKTI 148 e 437, SKTI 72 e 135. Os termos mais significativos foram:

- **Genes reprimidos em Benzamidine e em GORE3 (vs Control):** respiração celular e geração de metabólitos precursores e energia (Benzamidine; menor padj 3,1e-27) e membrana interna e complexos mitocondriais (GORE3; menor padj 3,4e-65).
- **Genes induzidos em Benzamidine e em GORE3 (vs Control):** organização e montagem de cílio (menor padj 5,9e-38 e 1,4e-37).
- **GORE3 vs SKTI:** reprimidos em cutícula de quitina e matriz extracelular de quitina (menor padj 6,2e-45), além do complexo mitocondrial; induzidos em ciclo celular mitótico (padj 1,3e-09).
- **SKTI vs Control:** reprimidos em transporte de ânions e atividade de transportadores transmembrana (padj 9,8e-14); induzidos em ribossomo citosólico, cílio e decaimento de mRNA mediado por nonsense (padj 3,2e-09 a 5,8e-08).

O fgsea (6.416 termos, ranking pela estatística de Wald) recuperou 772 (Benzamidine), 1.627 (GORE3 vs Control), 2.257 (GORE3 vs SKTI) e 797 (SKTI) termos com FDR < 0,05; a divisão por sinal do escore é 182/590, 953/674, 1.753/504 e 125/672 (positivo/negativo, respectivamente). Tabelas: `figuras/05_enriquecimento/tabelas/`.

### 3.6 Genes compartilhados entre os tratamentos ✅

Dos genes DE contra o Control, **1.325 são DE nos três tratamentos** (591 induzidos e 681 reprimidos em todos), e em 1.272 deles (96 %) o log2FC tem o mesmo sinal nos três. Benzamidine e GORE3 compartilham mais genes entre si que cada um com o SKTI (interseção só dos dois: 1.426; Benzamidine e SKTI: 545; GORE3 e SKTI: 278). Genes exclusivos: GORE3 1.683, Benzamidine 775, SKTI 363. A lista de genes de cada região está em `figuras/04_de/tabelas/venn_DE_vs_Control_genes.csv`.

**Figura 11.** Diagrama de Venn dos genes DE (todos, induzidos, reprimidos) nos três contrastes contra o Control (`figuras/04_de/venn_DE_vs_Control.png`).

### 3.7 Sensibilidade por réplica e por modelo ✅

Fração dos genes DE do cenário completo que se mantém (Jaccard entre parênteses; correlação do log2FC ≥ 0,92 em todos os cenários):

| Contraste | sem biblioteca 18 | sem biblioteca 11 | sem lote |
|---|---:|---:|---:|
| Benzamidine vs Control | 99,2 % (0,93) | 93,3 % (0,89) | 92,5 % (0,79) |
| SKTI vs Control | 98,9 % (0,87) | **62,5 % (0,58)** | 91,7 % (0,81) |
| GORE3 vs Control | 93,0 % (0,84) | 98,6 % (0,96) | 97,5 % (0,96) |
| GORE3 vs SKTI | 88,1 % (0,72) | 79,1 % (0,65) | 94,5 % (0,85) |

O **SKTI vs Control depende da biblioteca 11**: sem ela, só 62,5 % dos genes DE se mantêm (2.056 DE contra 2.936 no cenário completo; correlação de log2FC 0,925, a menor da tabela). O GORE3 vs SKTI, que usa o SKTI como referência, também é moderadamente sensível (79 % sem a 11; 88 % sem a 18). Como retirar uma réplica deixa só duas no grupo, parte da queda é perda de poder e não se separa aqui do efeito próprio da biblioteca 11 (que no PCA, seção 3.3, está distante de 12 e 13). Nenhuma amostra foi excluída. Tabela: `figuras/06_extras/tabelas/sensibilidade_de.csv`.

### 3.8 Fatores de transcrição ✅

Foram identificados **185 TFs** pelo critério de domínio de ligação a DNA (famílias mais frequentes: homeobox 53 genes, forkhead 19, zf-C4 16, bZIP 9 + 7). Os TFs estiveram **depletados** entre os genes reprimidos do GORE3 vs Control (24 observados, 38,8 esperados; razão 0,62; p bilateral 0,006; padj 0,025) e do GORE3 vs SKTI (18 contra 31,9; razão 0,56; padj 0,025); o controle pareado por decil de expressão manteve a depleção (nulo médio 38,2 e 31,8; p empírico 0,004 e 0,0045). Nos demais seis conjuntos não houve desvio com padj < 0,05 (razões de 0,55 a 1,26; menor padj entre eles 0,12). Tabelas: `figuras/06_extras/tabelas/tf_por_conjunto.csv` e `censo_familias_tf.csv`.

### 3.9 Coexpressão (WGCNA) ✅

A rede incluiu **13.455 genes**, *soft power* 20 (R² = 0,81) e **20 módulos** (maior: 1.733 genes; 27 genes em `grey`). Dos 84 pares módulo × grupo, 27 tiveram p < 0,05 e **16 padj < 0,05** (Fig. 12). Os módulos de maior associação e seus termos GO mais enriquecidos foram:

| Módulo (genes) | Grupo (correlação; padj) | Termos GO mais enriquecidos |
|---|---|---|
| `brown` (1.585) | GORE3 (+0,91; 0,0008) | replicação e metabolismo de DNA, transição G1/S |
| `green` (1.191) | GORE3 (−0,94; 0,0002) | cutícula de quitina, ribossomo mitocondrial |
| `yellow` (1.246) | GORE3 (−0,77; 0,025) | complexo e membrana interna mitocondrial |
| `red` (1.149) | GORE3 (+0,81; 0,013); Control (−0,77; 0,025) | ligação à cromatina, desenvolvimento de apêndice |
| `pink` (550) | Benzamidine (+0,97; < 0,0001) | resposta a proteína mal enovelada no retículo endoplasmático (padj dos termos 0,015–0,03) |
| `cyan` (303) | Benzamidine (−0,93; 0,0002) | nenhum termo significativo |
| `tan` (326) | SKTI (+0,95; 0,0001) | cutícula e matriz extracelular de quitina |
| `turquoise` (1.733) | Control (+0,89; 0,002) | transporte de ânions, metabolismo de carboidratos |
| `grey60` (212) | Control (+0,87; 0,003) | catalase, degradação de peróxido de hidrogênio |

Os módulos associados ao GORE3 coincidem em direção com o enriquecimento da DE (mitocôndria em baixa; ciclo celular em alta), e cutícula de quitina aparece em sentidos opostos em GORE3 (`green`) e SKTI (`tan`). O módulo `pink` (Benzamidine) sugere estresse de retículo endoplasmático, sinal que não apareceu nos termos da DE; tem enriquecimento fraco e deve ser tratado como hipótese. Com três réplicas por grupo, as correlações módulo–tratamento são facilmente altas e a rede é exploratória (seção 2.14). **Figura 12.** Heatmap módulo × tratamento (`figuras/06_extras/heatmap_modulo_tratamento.png`); dendrograma em `dendrograma_modulos.png`. Tabelas: `figuras/06_extras/tabelas/`.

### 3.10 lncRNA ✅

A montagem e a comparação com a anotação geraram 3.240 transcritos de classe `u` ou `x` com ≥ 200 nt; o CPC2 classificou **2.759 como não codificantes** (481 codificantes, descartados): **2.253 intergênicos e 506 antisense**, dos quais 1.264 (45,8 %) são multiexônicos. Após o filtro de expressão, 2.718 lncRNAs entraram no DESeq2; os testados (padj definido) e os DE (padj < 0,05, |log2FC| ≥ 1) foram:

| Contraste | Testados | Up | Down |
|---|---:|---:|---:|
| Benzamidine vs Control | 2.045 | 171 | 201 |
| SKTI vs Control | 2.045 | 161 | 152 |
| GORE3 vs Control | 1.962 | 131 | 137 |
| GORE3 vs SKTI | 2.045 | 125 | 180 |

Tabelas: `figuras/06_extras/tabelas/lncrna_final.csv` (candidatos com tipo, éxons, comprimento e probabilidade codificante). Não houve filtro de homologia proteica (seção 2.15), de modo que parte dos candidatos pode ser codificante não detectada pelo CPC2.

### 3.11 Splicing diferencial ✅

O rMATS e o MAJIQ rodaram nos quatro contrastes. Genes com evento significativo (união dos métodos) e o cruzamento com os genes DE:

| Contraste | rMATS | MAJIQ | União | Em DE *down* (p) | Em DE *up* (p) |
|---|---:|---:|---:|---|---|
| Benzamidine vs Control | 711 | 386 | 918 | 163 de 1.960 (0,080) | 101 de 2.111 (1,0) |
| SKTI vs Control | 576 | 209 | 700 | 91 de 1.208 (0,0037) | 40 de 1.303 (1,0) |
| GORE3 vs Control | 643 | 424 | 858 | **250 de 2.559 (2,6e-9)** | 92 de 2.153 (1,0) |
| GORE3 vs SKTI | 732 | 331 | 892 | 147 de 2.106 (0,75) | 74 de 1.080 (0,74) |

Genes com splicing alterado estão **sobre-representados entre os genes reprimidos do GORE3 vs Control** (p = 2,6e-9) e, mais fracamente, do SKTI vs Control (p = 0,0037); nos genes induzidos não há excesso. Os p-valores são unilaterais, **sem correção** para os oito testes por contraste (o do SKTI é o que mais perderia com a correção). As listas do rMATS e do MAJIQ concordam só em parte (a união é bem maior que cada lista isolada). Tabelas: `figuras/06_extras/tabelas/*_cross_reference.csv`.

**Execução das camadas complementares.** Na primeira execução (12/12) o lncRNA e o splicing falharam por caminhos de arquivo obsoletos (FASTA e GFF inexistentes) e pelo módulo do rMATS fora do `PYTHONPATH`; o MAJIQ falhou depois por um GFF sem linhas `gene` e o contraste GORE3 vs SKTI do lncRNA por falta do pacote `ashr` no ambiente R. As quatro causas foram corrigidas (`scripts/run_extras.sh`, `bin/extras/gff_add_genes.py`, instalação do `r-ashr` no ambiente `r-analysis`) e as camadas reexecutadas até o fim (13/12/2026), sem alterar parâmetros de análise.


## 4. Discussão

⏳ Após a etapa 5.

## 5. Limitações e decisões abertas

1. **Lote parcialmente confundido** com o tratamento (seção 2.2); a correção depende de Benzamidine e SKTI. Confirmar com a Macrogen flow cell/lane de cada entrega.
2. **n = 3 por grupo**: poder limitado; por isso a checagem com um segundo motor (edgeR) e o uso de GSEA sobre o ranking completo.
3. **Biblioteca 18** estava como "FatBody" no transcriptoma de lagarta e aqui é GORE3; confirmar o tecido de origem.
4. **Anotação funcional emprestada da lagarta** (mesmo genoma): cobertura GO/KO limitada à de um inseto não-modelo.
5. **Camadas complementares** (seções 3.7–3.11) são exploratórias: WGCNA com 12 amostras; lncRNA sem filtro de homologia; splicing com p-valores de cruzamento sem correção e concordância parcial entre rMATS e MAJIQ.
8. **SKTI vs Control depende da biblioteca 11** (62,5 % dos genes DE mantidos sem ela) e GORE3 vs SKTI é moderadamente sensível (seção 3.7); a biblioteca 18 (GORE3) também se afasta do grupo no PCA. Nenhuma amostra foi excluída; a sensibilidade deve ser reportada junto com a DE.
9. **Alinhador do splicing:** rMATS e MAJIQ usaram os BAMs do STAR, enquanto a lagarta usou subjunc (seção 2.16).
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
| 13/12/2026 | Resultados 3.4–3.11 (DE, enriquecimento, Venn, sensibilidade, TF, WGCNA, lncRNA, splicing), figuras 9–12; Métodos 2.12–2.16; limitações 5, 8 e 9. Resumo, Introdução e Discussão seguem pendentes. |
