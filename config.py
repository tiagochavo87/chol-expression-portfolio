"""Configuracoes centrais do projeto CHOL (TCGA-CHOL) - layout achatado."""
from pathlib import Path

# --- Projeto / GDC -----------------------------------------------------------
PROJECT_ID = "TCGA-CHOL"
DATA_CATEGORY = "Transcriptome Profiling"
DATA_TYPE = "Gene Expression Quantification"
WORKFLOW = "STAR - Counts"

GDC_FILES = "https://api.gdc.cancer.gov/files"
GDC_DATA = "https://api.gdc.cancer.gov/data"

# Tipos de amostra que entram na analise (sample_type -> condition)
SAMPLE_TYPE_MAP = {
    "Primary Tumor": "tumor",
    "Solid Tissue Normal": "normal",
}

# --- Parametros de analise ---------------------------------------------------
MIN_TOTAL_COUNTS = 10        # filtro de genes pouco expressos (soma >= 10)
PADJ_THRESHOLD = 0.05        # significancia
LFC_THRESHOLD = 1.0          # |log2FoldChange| relevante
TOP_HEATMAP_GENES = 30       # genes no heatmap
HIGHLIGHT_GENES = ["FGFR2", "IDH1", "IDH2", "ERBB2", "KRAS"]  # alvos acionaveis

# --- Caminhos (tudo relativo a esta pasta) -----------------------------------
ROOT = Path(__file__).resolve().parent
DATA_RAW = ROOT / "data" / "raw"
RESULTS = ROOT / "results"
FIGURES = ROOT / "figures"

for _p in (DATA_RAW, RESULTS, FIGURES):
    _p.mkdir(parents=True, exist_ok=True)

# Arquivos intermediarios
METADATA_CSV = RESULTS / "metadata.csv"
COUNTS_CSV = RESULTS / "counts_matrix.csv"
GENE_NAMES_CSV = RESULTS / "gene_names.csv"
DESEQ_CSV = RESULTS / "deseq_results.csv"
NORMED_CSV = RESULTS / "normalized_counts.csv"
VOLCANO_PNG = FIGURES / "volcano.png"
HEATMAP_PNG = FIGURES / "heatmap.png"
