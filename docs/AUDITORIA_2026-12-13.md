# Auditoria do projeto da pupa — 13/12/2026

Escopo: dados e logs do servidor (`~/rna-seq-pupa`), resultados locais (`D:\RNA-Seq-pupa\resultados\pupa_noite`), repositório e `artigo.md`.
Só entra aqui o que foi verificado nesta sessão; o que não foi verificado está marcado.

## 1. Verificado e sem problema

| Item | Resultado |
|---|---|
| Tabelas de DE (4 contrastes) | `up + down = sig` em todos; todo gene `sig` cumpre padj_raw < 0,05 e \|log2FC\| ≥ 1; nenhum gene `ns` cumpre os dois; sem IDs duplicados. |
| Genes sem padj | 147 em todos os contrastes (filtragem independente do DESeq2): 12.207 linhas, 12.060 testados. Consistente. |
| Matriz normalizada | 12 amostras (2, 3, 4, 6, 7, 8, 11, 12, 13, 15, 16, 18), 12.207 genes, nenhum gene com soma zero. |
| Números do `artigo.md` §3.4–3.11 | Conferidos contra as tabelas ao escrever (DE, edgeR, GO, Venn, sensibilidade, TF, WGCNA, lncRNA, splicing). Um valor inventado (lncRNA, Benzamidine) foi achado e removido na mesma sessão. |
| Logs de DE e etapa 5 | Só avisos do Nextflow (`first` inútil em canal de valor) e as retentativas de STAR; nenhum erro final. |
| TF, WGCNA, sensibilidade, lncRNA, splicing | Terminaram com `FIM_0` / `concluida` (lncRNA e splicing após correções). |
| BAMs (totais de leituras) | `flagstat` atual de 11, 12, 16, 4 e 13 = total do `repro/flagstat.txt`; % de alinhamento único dentro da faixa do artigo. |

## 2. Falhas e riscos encontrados

| # | Achado | Gravidade | Ação sugerida |
|---|---|---|---|
| A1 | Os BAMs 4, 11, 12 e 16 foram **refeitos na execução da etapa 4** (arquivos de 12/12 22:55–23:13; o log mostra STAR com saída 139 e 132 e retentativas). A verificação por md5 do corpo (§3.2/3.3) vale para a execução anterior; os backups foram apagados. Só os totais do `flagstat` foram conferidos. A DE usa Salmon, mas lncRNA e splicing usaram estes BAMs. | Baixa (STAR é determinístico e os totais batem), mas o texto do artigo diz "idênticos aos verificados" | Declarar no artigo ou comparar `Log.final.out`/`SJ.out.tab` com os da etapa 3 se ainda existirem. |
| A2 | MAJIQ: 118 transcritos sem `geneID` (genes "LOC" sem mRNA intermediário) ficaram fora (aviso "mRNA skipped 118 times"). | Baixa | Declarar nos Métodos 2.16. |
| A3 | Cruzamento splicing × DE usou universo de 12.207 genes (tabela da DE), e a DE testou 12.060. | Baixa; o resultado de GORE3 (p = 2,6e-9) deve resistir | Refazer com 12.060; já declarado no texto. |
| A4 | p-valores do cruzamento splicing × DE sem correção para 8 testes por contraste; SKTI (p = 0,0037) é o mais exposto. | Média | Aplicar BH sobre os 8 p-valores unilaterais e atualizar §3.11. |
| A5 | rMATS e MAJIQ concordam só em parte (união ≫ cada lista); a interseção por contraste não foi calculada. | Média | Calcular e reportar a interseção. |
| A6 | O Venn (§3.6) foi pedido, mas o plano (`PLANO_PROXIMAS_ETAPAS.md` §2.2) adverte que conjuntos "exclusivos" são instáveis (lagarta: Jaccard 0,47–0,64 entre modelos). O texto lista genes exclusivos sem essa ressalva. | Média | Acrescentar a ressalva e recalcular a região de interseção também nos cenários da sensibilidade. |
| A7 | ~~A biblioteca 18 (GORE3) seria corpo gorduroso, como o ID-18 da lagarta?~~ **Resolvido em 13/12.** Na pupa a 18 é GORE3 (informado pelo grupo) e os dados concordam: ela compartilha com 15 e 16 a assinatura de cutícula apagada, que nenhuma outra biblioteca tem. Continua sendo a réplica mais dispersa (r = 0,30 e 0,36 com 15 e 16, contra 0,88 entre 15 e 16). A numeração não é a mesma da lagarta: lá o ID-18 era corpo gorduroso, aqui não. | Resolvida | Manter a 18, declarar a dispersão e usar o cenário "sem a 18" como sensibilidade (já feito). |
| A8 | Segue sem registro: tecido e idade das pupas, janela de exposição das lagartas, flow cell/lane de `run1` e `run2`, e o **mapeamento amostra → tratamento** (STATUS.md, pendência 2, só confirma 7 e 8 = Benzamidine e 13 = SKTI). | Alta | Confirmar com o grupo e com a Macrogen. |
| A9 | Portões: não há registro de `stage_report.py de` e `all` nem de conferência humana das figuras (MultiQC, PCA, volcanos). | Média | Rodar os relatórios e conferir as figuras. |
| A10 | README e `docs/ETAPAS.md` ainda descrevem splicing como futuro (rMATS-turbo 4.4 + LeafCutter); foram usados rMATS 4.3.0 e MAJIQ. | Baixa | Atualizar. |
| A11 | O servidor está fora de sincronia com o GitHub (`run_extras.sh` copiado por `scp`, `gff_add_genes.py` solto); `work/` ocupa 165 GB. | Baixa | Sincronizar (descartar as cópias locais do servidor e `git pull`); limpar `work/` só depois de fechar as análises. |
| A12 | Distância de Cook sem limiar calibrado (já declarado). | Informativa | — |
| **A13** | **Tratamento confundido com fase do desenvolvimento pupal.** Os genes de proteína de cutícula somam 2,3–5,8% do transcriptoma nas nove bibliotecas de Controle, Benzamidina e SKTI e **0,09% nas três do GORE3** (~40× menos, nas três réplicas). O eixo hormonal acompanha: no GORE3, E93 203 CPM contra 38–98 nos outros, HR3 379 contra 111–147, `shd` 77 contra 5–12, e quitina sintase (`kkv`) 178 contra 444–573. Os outros três grupos também não coincidem entre si (`ftz-f1` alto só no Controle; HR4 e E75 altos só na Benzamidina). No PCA é o PC2 que isola as três bibliotecas do GORE3. | **Alta — a maior do projeto** | Obter o protocolo de coleta (idade pupal por grupo). Depois disso, ou (a) declarar o confundimento e reescrever §3.4–3.9 com a ressalva, ou (b) reenquadrar o achado como efeito do tratamento sobre o ritmo da metamorfose. Enquanto não se decidir, não afirmar que os genes DE do GORE3 são resposta molecular ao inibidor. Evidência e figura: `D:\claude\interacao-rna-seq\resultados\troca_rotulos\`. |
| **A14** | **Possível troca de rótulo entre Benzamidina e SKTI na pupa, não resolvida.** Motivo da suspeita: o tratamento mais fraco é a Benzamidina na lagarta (488 DE) e o SKTI na pupa (2.511). Testes feitos: a concordância direta lagarta × pupa é nula (|ρ| ≤ 0,11) e não discrimina; o teste de âncora pelo GORE3 favorece a troca em 81/81 combinações, mas depende de uma âncora contaminada por A13; uma troca de tubo individual está descartada (11/12 bibliotecas caem no próprio grupo). | Alta | Conferir no caderno de bancada que tratamento recebeu cada tubo 6, 7, 8, 11, 12 e 13. Os dados não resolvem. Relatório: `D:\claude\interacao-rna-seq\resultados\troca_rotulos\RELATORIO.md`. |

## 3. Análises que ainda faltam

Em ordem de importância para a pergunta do trabalho:

0. **Antes de tudo: resolver A13.** Enquanto a idade das pupas por grupo não for conhecida, as seções 3.4 a 3.9 do artigo estão escritas sobre uma premissa não verificada.
1. **Conjuntos dirigidos** do plano (§4, etapa 5, camada dirigida), definidos antes de ver o resultado: (a) tripsinas/serino-proteases (166 curadas da lagarta), (b) eixo hormonal e metamorfose (E93, Br-C, Kr-h1, EcR/USP, JHE, JHEH), (c) autofagia/apoptose (Atg, caspases, catepsinas), (d) metabolismo de carboidrato e mitocondrial, (e) estresse oxidativo/detoxificação. FDR de BH dentro do conjunto de testes dirigidos. **Não foram executados** — exceto o eixo (b), adiantado em 13/12 para investigar A13 (`eixo_metamorfose_medias.csv`), ainda sem teste formal.
2. **Ponte larva × pupa** (plano, etapa 6): ver `D:\claude\interacao-rna-seq\PLANO_INTEGRACAO.md`.
3. **Figuras de enriquecimento** (goseq e fgsea): só existem tabelas.
4. Conferência dos portões (A9) e do BAM (A1).
5. Texto: Resumo, Introdução (exige literatura), Discussão, Métodos 2.1 (origem do inseto, tecido, RNA).
6. Opcional: validação por RT-qPCR (painel de 49 genes da lagarta; escolher alvos pela DE da pupa), varredura de literatura mais ampla antes de afirmar ineditismo.
