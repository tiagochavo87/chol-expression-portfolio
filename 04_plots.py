"""
04_plots.py
Gera os dois graficos do post:
  - volcano.png : log2FC vs -log10(padj), com alvos acionaveis destacados
  - heatmap.png : top genes diferenciais, tumor vs normal (z-score)
Usa backend Agg para rodar headless em Docker/servidor.
"""
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

import config as C

try:
    from adjustText import adjust_text
    HAS_ADJUST = True
except Exception:
    HAS_ADJUST = False


def volcano(res: pd.DataFrame) -> None:
    df = res.dropna(subset=["padj", "log2FoldChange"]).copy()
    df["neglog10padj"] = -np.log10(df["padj"].clip(lower=1e-300))

    up = (df["padj"] < C.PADJ_THRESHOLD) & (df["log2FoldChange"] >= C.LFC_THRESHOLD)
    down = (df["padj"] < C.PADJ_THRESHOLD) & (df["log2FoldChange"] <= -C.LFC_THRESHOLD)
    ns = ~(up | down)

    fig, ax = plt.subplots(figsize=(9, 7))
    ax.scatter(df.loc[ns, "log2FoldChange"], df.loc[ns, "neglog10padj"],
               s=8, c="#cccccc", alpha=0.6, label="ns")
    ax.scatter(df.loc[up, "log2FoldChange"], df.loc[up, "neglog10padj"],
               s=10, c="#d1495b", alpha=0.8, label="up (tumor)")
    ax.scatter(df.loc[down, "log2FoldChange"], df.loc[down, "neglog10padj"],
               s=10, c="#1b6ca8", alpha=0.8, label="down (tumor)")

    # destaca alvos acionaveis
    hl = df[df["gene_name"].isin(C.HIGHLIGHT_GENES)]
    texts = []
    if not hl.empty:
        ax.scatter(hl["log2FoldChange"], hl["neglog10padj"],
                   s=60, facecolors="none", edgecolors="black", linewidths=1.5,
                   zorder=5)
        for _, row in hl.iterrows():
            texts.append(ax.text(row["log2FoldChange"], row["neglog10padj"],
                                 row["gene_name"], fontsize=10,
                                 fontweight="bold"))
    if HAS_ADJUST and texts:
        adjust_text(texts, ax=ax,
                    arrowprops=dict(arrowstyle="-", color="black", lw=0.5))

    ax.axhline(-np.log10(C.PADJ_THRESHOLD), ls="--", c="grey", lw=0.8)
    ax.axvline(C.LFC_THRESHOLD, ls="--", c="grey", lw=0.8)
    ax.axvline(-C.LFC_THRESHOLD, ls="--", c="grey", lw=0.8)
    ax.set_xlabel("log2 Fold Change (tumor / normal)")
    ax.set_ylabel("-log10 (padj)")
    ax.set_title("Colangiocarcinoma vs tecido biliar normal (TCGA-CHOL)")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(C.VOLCANO_PNG, dpi=200)
    plt.close(fig)
    print(f">> Volcano salvo em {C.VOLCANO_PNG}")


def heatmap(res: pd.DataFrame) -> None:
    normed = pd.read_csv(C.NORMED_CSV, index_col=0)   # genes x amostras
    meta = pd.read_csv(C.METADATA_CSV, index_col=0)

    top = res.dropna(subset=["padj"]).head(C.TOP_HEATMAP_GENES)
    mat = normed.loc[normed.index.intersection(top.index)]
    # rotula linhas com gene_name quando disponivel
    labels = top["gene_name"].reindex(mat.index).fillna(mat.index.to_series())
    mat.index = labels.values

    logm = np.log2(mat + 1)
    z = logm.sub(logm.mean(axis=1), axis=0).div(logm.std(axis=1) + 1e-9, axis=0)

    cond = meta.loc[z.columns, "condition"]
    colors = cond.map({"tumor": "#d1495b", "normal": "#1b6ca8"})

    g = sns.clustermap(z, cmap="vlag", center=0,
                       col_colors=colors.values,
                       xticklabels=False, yticklabels=True,
                       figsize=(10, 9), cbar_pos=(0.02, 0.83, 0.03, 0.12))
    g.ax_heatmap.set_xlabel("amostras (vermelho=tumor, azul=normal)")
    g.fig.suptitle(f"Top {C.TOP_HEATMAP_GENES} genes diferenciais - TCGA-CHOL",
                   y=1.02)
    g.savefig(C.HEATMAP_PNG, dpi=200, bbox_inches="tight")
    plt.close(g.fig)
    print(f">> Heatmap salvo em {C.HEATMAP_PNG}")


def main() -> None:
    res = pd.read_csv(C.DESEQ_CSV, index_col=0)
    volcano(res)
    heatmap(res)


if __name__ == "__main__":
    main()
