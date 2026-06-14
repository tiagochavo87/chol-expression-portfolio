"""
03_deseq.py
Expressao diferencial tumor vs normal com PyDESeq2.
Salva a tabela de resultados (com gene_name) e as contagens normalizadas.

API alvo: pydeseq2 >= 0.4 (design por formula). Referencia = 'normal'
(escolhida por ordem alfabetica: normal < tumor).
"""
import numpy as np
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats

import config as C


def main() -> None:
    counts = pd.read_csv(C.COUNTS_CSV, index_col=0)          # genes x amostras
    meta = pd.read_csv(C.METADATA_CSV, index_col=0)          # index = file_id

    # PyDESeq2 espera amostras nas linhas, genes nas colunas
    counts = counts.T
    counts = counts.loc[meta.index]                          # alinha ordem

    # filtro de genes pouco expressos
    keep = counts.sum(axis=0) >= C.MIN_TOTAL_COUNTS
    counts = counts.loc[:, keep]
    print(f">> Genes apos filtro: {counts.shape[1]}")

    dds = DeseqDataSet(
        counts=counts,
        metadata=meta[["condition"]],
        design="~condition",
        refit_cooks=True,
    )
    dds.deseq2()

    stat = DeseqStats(dds, contrast=["condition", "tumor", "normal"])
    stat.summary()
    res = stat.results_df.copy()

    # anexa gene_name
    gmap = pd.read_csv(C.GENE_NAMES_CSV, index_col=0)
    res = res.join(gmap, how="left")
    res = res.sort_values("padj")
    res.to_csv(C.DESEQ_CSV)
    print(f">> Resultados salvos em {C.DESEQ_CSV}")

    # contagens normalizadas (para o heatmap)
    normed = pd.DataFrame(
        dds.layers["normed_counts"],
        index=dds.obs_names,
        columns=dds.var_names,
    ).T  # genes x amostras
    normed.to_csv(C.NORMED_CSV)
    print(f">> Contagens normalizadas salvas em {C.NORMED_CSV}")

    sig = res[(res["padj"] < C.PADJ_THRESHOLD) &
              (res["log2FoldChange"].abs() >= C.LFC_THRESHOLD)]
    print(f">> DEGs significativos (padj<{C.PADJ_THRESHOLD}, "
          f"|LFC|>={C.LFC_THRESHOLD}): {len(sig)}")


if __name__ == "__main__":
    main()
