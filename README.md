# Colangiocarcinoma (TCGA-CHOL): exploração de expressão diferencial

Exploração de **expressão diferencial tumor vs tecido biliar normal** em um dos
cânceres mais negligenciados da pesquisa, o colangiocarcinoma, usando dados 100%
públicos do TCGA via API do GDC. Pipeline em Python, reprodutível e containerizado.

> ⚠️ **Aviso de escopo.** Este é um projeto **exploratório**, com fim de
> aprendizado e demonstração técnica. **Não** é um estudo com rigor metodológico:
> não há correção de batch, coorte de validação, controle de variáveis clínicas
> nem revisão por pares. As conclusões são exploratórias, não inferências
> definitivas.

![Figura composta](figures/figure_composite.png)

---

## Pergunta

Quais genes estão diferencialmente expressos no colangiocarcinoma em relação ao
tecido biliar normal, e os alvos terapêuticos clássicos (FGFR2, IDH1) se revelam
no nível de expressão?

## Dados

- **Fonte:** The Cancer Genome Atlas (TCGA), projeto **TCGA-CHOL**, via NCI
  Genomic Data Commons (GDC), dados de acesso aberto.
- **Amostras:** 35 tumores primários e 9 tecidos normais adjacentes.
- **Tipo:** quantificação de expressão gênica (workflow STAR - Counts).

## Métodos

1. **Download (`01_download.py`):** consulta à API do GDC filtrando TCGA-CHOL,
   STAR - Counts, acesso aberto; condição (tumor/normal) derivada do
   `sample_type` retornado pela API.
2. **Matriz (`02_build_matrix.py`):** leitura dos arquivos
   `augmented_star_gene_counts.tsv` (coluna `unstranded`), descartando a linha de
   comentário do cabeçalho e as linhas-resumo do STAR (`N_*`).
3. **Expressão diferencial (`03_deseq.py`):** PyDESeq2 (porte do DESeq2),
   modelo `~condition`, referência = normal, contraste tumor vs normal. Filtro de
   genes com soma de contagens < 10.
4. **Figuras (`04`–`08`):** PCA, volcano (3 estilos), heatmaps (clusterizado,
   bubble, ridgeline, dumbbell), heatmap de alvos acionáveis e figura composta.

**Limiares de significância:** padj < 0.05 e |log2FoldChange| ≥ 1.

## Principais achados (exploratórios)

- **38.846** genes testados; **10.774** diferencialmente expressos
  (**6.385** aumentados no tumor, **4.389** reduzidos).
- As amostras se separam por condição no agrupamento hierárquico, indicando sinal
  biológico forte.
- **FGFR2** (alvo acionável mais celebrado no CHOL, via fusões gênicas):
  **não significativo** no nível de expressão (log2FC ≈ +0,5; padj ≈ 0,36).
- **IDH1** e **IDH2**: significativamente reduzidos no tumor.
- **FGFR1** e **FGFR3** aumentados; **ERBB2, KRAS, BRAF** não significativos.

**Interpretação:** a relevância clínica de FGFR2 (fusões) e IDH1 (mutação
pontual) no colangiocarcinoma é estrutural/genômica, não necessariamente
transcricional. Uma análise só de expressão não captura esses alvos, o que
reforça o valor de abordagens multiômicas.

## Limitações

- Coorte pequena, especialmente o grupo normal (n = 9).
- Sem correção de efeito de batch ou de covariáveis clínicas.
- Sem coorte de validação independente.
- Apenas expressão (transcriptoma); eventos estruturais e mutacionais não são
  avaliados.

## Estrutura do repositório

```
.
├── run_pipeline.py        # roda 01 a 04 em ordem
├── 01_download.py         # consulta + download do GDC
├── 02_build_matrix.py     # matriz de contagens + mapa de nomes
├── 03_deseq.py            # expressão diferencial (PyDESeq2)
├── 04_plots.py            # volcano + heatmap simples
├── 05_figure.py           # figura composta (versão inicial)
├── 06_variants.py         # variantes de volcano e heatmap
├── 07_targets.py          # heatmap dos alvos acionáveis
├── 08_composite.py        # figura composta final (publicação)
├── config.py              # parâmetros e caminhos
├── Dockerfile
├── docker-compose.yml
├── requirements.txt
├── figures/               # PNGs gerados
└── results/               # tabelas (DEGs, metadados)
```

## Como rodar

### Docker (recomendado)
```bash
docker compose up --build          # pipeline completo (01 a 04)
docker compose run --rm chol python 08_composite.py   # figura composta
```

### Local (Python 3.11+)
```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python run_pipeline.py
python 08_composite.py
```

## Reprodutibilidade

Dados baixados em tempo de execução direto do GDC; nada é incluído no
repositório (ver `.gitignore`). Ambiente fixado em `requirements.txt` e
encapsulado no `Dockerfile`.

## Licença e dados

Código sob licença MIT. Dados de domínio público do NCI GDC (TCGA-CHOL).

## Autor

Tiago Fernando Chaves — Biólogo (CRBio 081786/03), PhD em Biologia Celular e do
Desenvolvimento (UFSC). Bioinformática e medicina de precisão.
