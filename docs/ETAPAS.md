# Execução em etapas — roteiro de conferência

Cada etapa é lançada **sozinha**, conferida (você + Claude Code + modelo local) e só então a próxima é liberada.
Todas usam `-resume`: a etapa N+1 reaproveita o que a N já calculou.

```bash
ssh eulalio@200.235.143.10
cd ~/RNA-Seq-pupa-gore3 && git pull                      # regra: sempre sincronizar antes
export PATH=~/miniforge3/envs/nf-core-env/bin:$PATH
screen -S pupa_<etapa>                                     # regra: Nextflow sempre em screen
nextflow run main.nf -profile debian,reuse_larva --until <etapa> -resume
python3 scripts/stage_report.py <etapa>                    # resumo compacto para conferir
```

Layout no servidor: `~/rna-seq-pupa/{fastq,md5,results,work,logs}`; o repositório fica em `~/RNA-Seq-pupa-gore3`.

| # | `--until` | O que roda | Portão (só avance se…) | Se falhar |
|---|---|---|---|---|
| 1 | `qc` | validação, FastQC, fastp, MultiQC | 12/12 amostras; ≥ 90 % das reads sobrevivem ao fastp; Q30 ≥ 90 %; adaptadores e poly-G tratados; sem amostra destoante no MultiQC | revisar `fastp_*` em `nextflow.config`; reler o FASTQ suspeito |
| 2 | `align` | + STAR 2-pass, strandedness | unique ≥ 70 % em todas; `strandedness.csv` com consenso **ISR** (esperado para TruSeq stranded) e fração reverse ≥ 0,8 em todas | consenso ≠ ISR ou amostras discordando → **parar** e investigar (troca de amostra? biblioteca não stranded?) |
| 3 | `quant` | + featureCounts, Salmon, tximport, QC de amostra | Salmon ≥ 60 % mapeado; featureCounts Assigned ≥ 55 %; ~15,8 mil genes no tximport; PCA separa grupos e **não** separa por lote (7, 8, 13 = run2) | amostra outlier → decidir com justificativa técnica; lote dominando PC1 → discutir antes da DE |
| 4 | `de` | + DESeq2, edgeR | desenho `~ lote + condition` usado (não caiu para `~ condition`); concordância DESeq2×edgeR (Jaccard) razoável; contagens de DE coerentes com a lagarta | revisar filtro/outliers |
| 5 | `all` | + goseq, fgsea, figuras | termos enriquecidos biologicamente plausíveis | — |

## Como conferir cada portão

1. **Você (manual):** abrir `results/01_qc/multiqc_report.html` (e `results/05_qc_amostra/pca_amostras.png` na etapa 3).
2. **Script:** `python3 scripts/stage_report.py <etapa>` imprime tabelas por amostra e uma linha `[ATENÇÃO]` para cada valor fora do limiar.
3. **Claude Code:** cole a saída do script (ou aponte `results/`) e peça a leitura crítica; ele deve comparar com os limiares da tabela acima.
4. **Modelo local (Ollama `qwen`):** `python3 scripts/stage_report.py quant | ollama run qwen "Resuma anomalias nesta saída de QC de RNA-Seq"`. Use só como segunda opinião: o modelo local já fabricou fatos em síntese anterior (ver memória do consolidador); **nunca** como única verificação.

Registre a decisão de cada portão (data, quem conferiu, o que mudou) em `logs/CONFERENCIA.md` no servidor ou em um commit.

## Integridade dos dados (feita em 11/12/2026)

24/24 FASTQ conferidos contra as listas md5 da Macrogen (`md5/macrogen_all.md5`), 45,37 GB; log em `~/rna-seq-pupa/logs/md5_check.log`.
Para repetir: `cd ~/rna-seq-pupa/fastq && md5sum -c ../md5/macrogen_all.md5`.
