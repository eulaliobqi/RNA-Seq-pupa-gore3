# RNA-Seq-pupa-gore3

Pipeline **Nextflow DSL2** para o RNA-Seq bulk de **pupas de *Anticarsia gemmatalis*** (lagarta-da-soja), do FASTQ bruto até genes diferencialmente expressos (DE), enriquecimento funcional e figuras.

É o projeto-irmão do transcriptoma da lagarta (GORE3 / SKTI / benzamidina): mesmo genoma, mesma anotação, mesma estatística — adaptado para as pupas e atualizado com as boas práticas atuais.

> **Status:** v0.1.0 — pipeline escrito e validado (`nextflow lint` limpo; scripts R testados com dados sintéticos). **Ainda não rodado nos dados reais.** Desenho experimental definido (ver [seção 4](#4-desenho-experimental-e-pendências)).

---

## 1. O que é este projeto, em uma página

| | |
|---|---|
| **Organismo** | *Anticarsia gemmatalis* (Lepidoptera: Erebidae), fase de pupa |
| **Pergunta** | Como o tratamento (inibidores de tripsina: benzamidina, SKTI, GORE3) altera o transcriptoma da pupa? |
| **Dados** | 12 bibliotecas TruSeq stranded mRNA, Illumina PE 151 pb (Macrogen, pedido HN00292444), ~22–33 M de pares por amostra |
| **Entregas** | 09/11/2026 (9 amostras: 2, 3, 4, 6, 11, 12, 15, 16, 18) e 12/11/2026 (3 amostras: 7, 8, 13) |
| **Genoma** | NCBI RefSeq `GCF_050436995.1` (ilAntGemm2), o mesmo da lagarta |
| **Servidor** | Debian, 32 núcleos, 188 GB RAM; FASTQ em `/home/eulalio/rna-seq-pupa/` |

### Fluxo (como os dados andam)

```
samplesheet.tsv + contrasts.tsv
        │
   [0] validação ─────────────── falha cedo se faltar arquivo, grupo ou contraste
        │
   [1] FastQC (bruto) + fastp (adaptadores, poly-G, Q20, ≥50 pb)
        │
   [2] genoma: GFF→GTF, correção de gene_id, índice STAR, índice Salmon (decoy + keepDuplicates)
        │
   [3] STAR 2-pass ──► decisão empírica de strandedness (featureCounts -s 0/1/2)
        │
   [4] Salmon (selective alignment, --gcBias --seqBias) ──► tximport ──► dds
       featureCounts (checagem cruzada gene × transcrito)
        │
   [5] QC de amostra: PCA, distâncias, Cook   ◄── "portão": olhar ANTES da DE
        │
   [6] DESeq2 (~ lote + condição) + edgeR-QL (2º motor) ──► concordância
        │
   [7] goseq (ORA, viés de comprimento) + fgsea (GSEA, ranking completo)
        │
   [8] volcano, MA, heatmap, MultiQC
```

Cada etapa publica sua saída em `results/NN_etapa/`, e o `--until` permite parar em qualquer ponto (`qc`, `align`, `quant`, `de`, `all`).

---

## 2. Como rodar

### 2.1 Pré-requisitos (servidor)

- Nextflow ≥ 25.10 (testado com **26.04.6**, sintaxe estrita). No servidor: `~/miniforge3/envs/nf-core-env/bin/nextflow`.
- `micromamba`/`mamba` (**nunca `conda` puro** — o `nextflow.config` usa `conda.useMicromamba = true`). Os ambientes são criados sozinhos a partir de `envs/*.yml` na primeira execução.
- Rodar **sempre dentro de `screen`** (um processo em background puro pode morrer por SIGTTOU).

### 2.2 Passo a passo

```bash
ssh eulalio@200.235.143.10
git clone https://github.com/eulaliobqi/RNA-Seq-pupa-gore3.git && cd RNA-Seq-pupa-gore3   # ou git pull
export PATH=~/miniforge3/envs/nf-core-env/bin:$PATH

# 1. Conferir/editar os dois arquivos de desenho
$EDITOR assets/samplesheet.tsv assets/contrasts.tsv

# 2. Rodar POR ETAPAS, conferindo cada uma antes da seguinte (roteiro e limiares em docs/ETAPAS.md)
screen -S pupa
nextflow run main.nf -profile debian,reuse_larva --until qc    -resume   # só QC + fastp (~1 h)
nextflow run main.nf -profile debian,reuse_larva --until quant -resume   # + alinhamento, Salmon, QC de amostra
nextflow run main.nf -profile debian,reuse_larva --until all   -resume   # + DE, enriquecimento, figuras
python3 scripts/stage_report.py quant     # resumo compacto de uma etapa já rodada, para conferir
```

Layout no servidor: `~/rna-seq-pupa/{fastq,md5,results,work,logs}` (o perfil `debian` já aponta `outdir` e `workDir` para lá).

`-profile reuse_larva` reaproveita o índice STAR, o índice Salmon, o GTF e o `tx2gene` já construídos para a lagarta (mesmo genoma e mesmas leituras de 151 pb), economizando 1–2 h. Sem esse perfil, tudo é construído do zero.

### 2.3 Samplesheet (`assets/samplesheet.tsv`, separada por TAB)

| coluna | significado |
|---|---|
| `sample` | ID da biblioteca (o número do tubo Macrogen) |
| `fastq_1`, `fastq_2` | caminhos absolutos dos FASTQ R1/R2 |
| `condition` | grupo experimental (`Control`, `Benzamidine`, `SKTI`, `GORE3`); `NA` bloqueia `--until de/all` |
| `lote` | corrida de sequenciamento (`run1_20261109`, `run2_20261112`) — entra no modelo como covariável |
| `include` | `1` inclui, `0` exclui a amostra da análise |

`assets/contrasts.tsv` lista os contrastes (`contrast_id`, `group_test`, `group_ref`). A primeira referência é o nível-base do modelo.

### 2.4 O que sai

| Pasta em `results/` | Conteúdo |
|---|---|
| `00_preflight/` | samplesheet validada + relatório de avisos |
| `01_qc/` | FastQC, fastp (JSON/HTML), **`multiqc_report.html`** |
| `02_genome/` | GTF corrigido, índices, `tx2gene.tsv` |
| `03_align/` | BAMs do STAR, `strandedness.csv` (a evidência da decisão) |
| `04_quant/` | Salmon, featureCounts, matrizes gene-nível (contagens, TPM, length-scaled) |
| `05_qc_amostra/` | PCA, mapa de distâncias, Cook, VST |
| `06_de/` | tabelas DESeq2 por contraste (`all/sig/up/down`), VST, contagens normalizadas, concordância com edgeR |
| `07_enriquecimento/` | goseq (up/down) e fgsea por contraste |
| `08_figuras/` | volcano, MA, heatmap (PNG 300 dpi + PDF) |
| `pipeline_info/` | relatório de execução, trace, timeline, DAG |

---

## 3. Decisões metodológicas (e por quê)

| Etapa | Escolha | Motivo |
|---|---|---|
| Trimagem | fastp, detecção automática de adaptadores PE + poly-G | bibliotecas de fluxo moderno (NovaSeq) geram caudas poly-G; relatório JSON entra no MultiQC |
| Alinhamento | STAR 2.7.11b, 2-pass | BAMs para checagem de strandedness, QC e (futuro) splicing |
| Strandedness | **medida**, não presumida: featureCounts `-s 0/1/2` em todas as amostras; consenso obrigatório | assumir a fita errada descarta ~metade das leituras sem erro visível; TruSeq stranded deve dar *reverse* (Salmon `ISR`) |
| Quantificação | Salmon 1.10.3, selective alignment, **genoma inteiro como decoy**, `--keepDuplicates` | genoma de inseto não-modelo, anotação incompleta: o decoy evita atribuir leituras genômicas a transcritos; `keepDuplicates` preserva ~800 genes que o Salmon colapsaria |
| De transcrito a gene | tximport (offset de comprimento no DESeq2) | corrige viés de comprimento/isoforma; ponte oficial recomendada |
| Filtro | ≥10 contagens em ≥ *n* amostras (*n* = menor grupo) | filtro da vinheta do DESeq2; independente do número de grupos |
| Modelo | `~ lote + condition` se estimável; senão `~ condition` (com aviso) | a corrida de sequenciamento é covariável técnica; se confundida com tratamento, não há correção possível |
| Teste | Wald contra zero; LFC encolhido (**apeglm**, ou **ashr** para contrastes entre dois não-referência); DE = padj < 0,05 e \|LFC\| ≥ 1 | convenção do projeto da lagarta (permite comparar os dois organismos); o encolhimento estabiliza LFC de genes pouco expressos |
| 2º motor | edgeR quasi-likelihood sobre contagens length-scaled | concordância entre dois motores é a melhor defesa de um resultado com n = 3 |
| Enriquecimento | **fgsea** no ranking completo (estatística de Wald) + **goseq** (ORA com viés de comprimento), up e down **separados** | GSEA é mais robusto que ORA com poucas réplicas; ORA sem correção de comprimento superestima termos de genes longos |
| Anotação | GO via eggNOG-mapper/InterProScan do proteoma da lagarta (mesmos `gene_id`), termos obsoletos já removidos | regenerar levaria horas sem ganho analítico (mesmo genoma) |
| Reprodutibilidade | ambientes pinados (`envs/`), `set.seed`, `sessionInfo`, relatório de execução do Nextflow | |

### Literatura de apoio

Só estão listados trabalhos cuja existência foi verificada no PubMed.

| Tema | Referência (PMID / DOI) |
|---|---|
| Salmon | Patro et al. 2017 — PMID 28263959, 10.1038/nmeth.4197 |
| tximport | Soneson et al. 2015 — PMID 26925227, 10.12688/f1000research.7563.2 |
| Benchmark de quantificadores | PMID 34034652, 10.1186/s12859-021-04198-1 |
| DESeq2 | Love et al. 2014 — PMID 25516281, 10.1186/s13059-014-0550-8 |
| edgeR | Robinson et al./Zhou et al. — PMID 24485249, 10.1186/gb-2014-15-2-r29 |
| apeglm | Zhu et al. 2019 — PMID 30395178, 10.1093/bioinformatics/bty895 |
| Filtragem independente / IHW | Ignatiadis et al. 2016 — PMID 27240256, 10.1038/nmeth.3885 |
| dupRadar (duplicação) | Sayols et al. 2016 — PMID 27769170, 10.1186/s12859-016-1276-2 |
| goseq | Young et al. 2010 — PMID 20132535, 10.1186/gb-2010-11-2-r14 |
| eggNOG-mapper v2 | Cantalapiedra et al. 2021 — PMID 34597405, 10.1093/molbev/msab293 |
| rMATS-turbo | PMID 38396040, 10.1038/s41596-023-00944-2 |
| LeafCutter | Li et al. 2018 — PMID 29229983, 10.1038/s41588-017-0004-9 |
| MAJIQ v2 | PMID 36869033, 10.1038/s41467-023-36585-y |
| SUPPA2 | Trincado et al. 2018 — PMID 29571299, 10.1186/s13059-018-1417-1 |
| WGCNA | Langfelder & Horvath 2008 — PMID 19114008, 10.1186/1471-2105-9-559 |
| nf-core | Ewels et al. 2020 — PMID 32055031, 10.1038/s41587-020-0439-x |

*Sem referência verificada nesta busca:* decoy-aware do Salmon, fgsea, covariável de lote no DESeq2, RSeQC/Qualimap, InterProScan. Cite-os diretamente das fontes ao escrever o manuscrito.

**Por que não `nf-core/rnaseq` direto?** É o padrão da área (versão 3.28 na data desta escrita; `strandedness: auto`, `--fail_on_*`), e é a alternativa recomendada se este pipeline próprio virar um custo de manutenção. Optamos por um pipeline próprio porque (i) o genoma NCBI/GFF3 exige correção de `gene_id` já conhecida do projeto da lagarta, (ii) reaproveita índices/anotação existentes, (iii) mantém a estatística idêntica à da lagarta, e (iv) o servidor não garante container engine. O nf-core pode ser usado como **verificação cruzada** das contagens.

---

## 4. Desenho experimental e pendências

| Grupo | Bibliotecas | Corrida (lote) |
|---|---|---|
| Control | 2, 3, 4 | run1 (09/11) |
| Benzamidine | 6 · 7, 8 | run1 · run2 (12/11) |
| SKTI | 11, 12 · 13 | run1 · run2 |
| GORE3 | 15, 16, 18 | run1 |

Contrastes: Benzamidine, SKTI e GORE3 vs Control, mais GORE3 vs SKTI (`assets/contrasts.tsv`).

1. **Lote parcialmente confundido** — a corrida 2 só tem 7, 8 e 13. Control e GORE3 estão inteiros na corrida 1, então o termo `lote` é estimado apenas a partir de Benzamidine e SKTI (que têm amostras nas duas corridas). O modelo `~ lote + condition` é estimável (checado automaticamente), mas Benzamidine/SKTI vs Control dependem dessa correção: confira no PCA (`05_qc_amostra/`) se as amostras 7, 8, 13 se separam por corrida. Confirmar com a Macrogen (Silvia) flow cell/lane de cada entrega.
2. **Amostra 18** — era "FatBody" no projeto da lagarta; aqui está como GORE3 (pupa). Confirmar o tecido.
3. ~~Integridade dos FASTQ~~ — **feito em 11/12/2026**: 24/24 md5 conferidos no servidor (45,37 GB).

## 5. Roteiro (fora do escopo da v0.1)

- **Splicing diferencial**: rMATS-turbo 4.4 sobre os BAMs do STAR (+ LeafCutter independente de anotação como 2ª camada), como no projeto da lagarta.
- **Coexpressão (WGCNA)**: só como análise exploratória — com 12 amostras os módulos são instáveis (recomenda-se ≥ 15).
- **lncRNA** (StringTie + CPC2) e **fatores de transcrição**, como P9 da lagarta.
- Testes `nf-test` e CI com `nextflow lint`.

## 6. Estrutura do repositório

```
main.nf                 fluxo principal (--until controla até onde vai)
nextflow.config         parâmetros e perfis
conf/                   base, debian (servidor), reuse_larva, test
modules/local/          processos: preflight, qc_trim, genome, align, quant, de, multiqc
bin/                    scripts R/Python/awk (um por etapa)
envs/                   ambientes micromamba pinados
assets/                 samplesheet, contrasts, config do MultiQC
tests/                  dados sintéticos + teste de fumaça dos scripts R
docs/ETAPAS.md          roteiro de execução em etapas e portões de conferência
scripts/stage_report.py resumo de QC por etapa (só leitura)
```

### Teste rápido dos scripts (sem Nextflow, sem dados reais)

```bash
micromamba create -y -n pupa-r -f envs/r-analysis.yml
micromamba run -n pupa-r bash tests/run_synthetic.sh /tmp/pupa_synth
```

## 7. Como citar / contato

Ver `CITATION.cff`. Eulalio Santos — UFV, BIOAGRO/INCT-IPP. Licença MIT.
