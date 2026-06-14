"""
06_variants.py
Gera TODAS as variantes de volcano e de heatmap como imagens separadas,
para comparar e escolher. Le os resultados ja existentes em results/.

Volcanos:   volcano_hexbin.png, volcano_marginal.png, volcano_editorial.png
Heatmaps:   heat_clustered.png, heat_bubble.png, heat_ridgeline.png,
            heat_dumbbell.png

Ajustes:
  - alvos significativos: circulo/rotulo preto
  - alvos ns: circulo/rotulo cinza + sufixo " (ns)"
  - todos os volcanos mostram a contagem up/down
"""
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.gridspec import GridSpec

import config as C

TUMOR = "#d1495b"
NORMAL = "#0b7a75"
NS_GREY = "#9aa0a6"
PALETTE = {"tumor": TUMOR, "normal": NORMAL}

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.titlesize": 14,
    "axes.titleweight": "bold",
    "axes.spines.top": False,
    "axes.spines.right": False,
})

try:
    from adjustText import adjust_text
    HAS_ADJUST = True
except Exception:
    HAS_ADJUST = False

try:
    from scipy.stats import gaussian_kde
    HAS_KDE = True
except Exception:
    HAS_KDE = False


def load():
    res = pd.read_csv(C.DESEQ_CSV, index_col=0)
    normed = pd.read_csv(C.NORMED_CSV, index_col=0)
    meta = pd.read_csv(C.METADATA_CSV, index_col=0)
    samples = [s for s in normed.columns if s in meta.index]
    return res, normed[samples], meta.loc[samples]


def _prep_volcano(res):
    df = res.dropna(subset=["padj", "log2FoldChange"]).copy()
    df["nlp"] = -np.log10(df["padj"].clip(lower=1e-300))
    return df


def _is_sig(row):
    return (row["padj"] < C.PADJ_THRESHOLD) and \
           (abs(row["log2FoldChange"]) >= C.LFC_THRESHOLD)


def _counts(df):
    up = ((df["padj"] < C.PADJ_THRESHOLD) &
          (df["log2FoldChange"] >= C.LFC_THRESHOLD)).sum()
    down = ((df["padj"] < C.PADJ_THRESHOLD) &
            (df["log2FoldChange"] <= -C.LFC_THRESHOLD)).sum()
    return int(up), int(down)


def _add_count_legend(ax, df, loc="upper right"):
    up, down = _counts(df)
    handles = [
        plt.Line2D([], [], marker="o", ls="", color=TUMOR, label=f"up: {up}"),
        plt.Line2D([], [], marker="o", ls="", color=NORMAL, label=f"down: {down}"),
    ]
    ax.legend(handles=handles, frameon=False, loc=loc, fontsize=9, ncol=2)


def _highlight(ax, df):
    """Marca os alvos: significativo=preto, ns=cinza com '(ns)'."""
    hl = df[df["gene_name"].isin(C.HIGHLIGHT_GENES)]
    texts = []
    for _, r in hl.iterrows():
        sig = _is_sig(r)
        edge = "black" if sig else NS_GREY
        color = "black" if sig else NS_GREY
        weight = "bold" if sig else "normal"
        suffix = "" if sig else " (ns)"
        ax.scatter(r["log2FoldChange"], r["nlp"], s=80, facecolors="none",
                   edgecolors=edge, linewidths=1.8, zorder=6)
        texts.append(ax.text(r["log2FoldChange"], r["nlp"],
                             f"{r['gene_name']}{suffix}", fontsize=11,
                             fontweight=weight, color=color, zorder=7))
    if HAS_ADJUST and texts:
        adjust_text(texts, ax=ax,
                    arrowprops=dict(arrowstyle="-", color=NS_GREY, lw=0.6))


# ============================= VOLCANOS ======================================
def volcano_hexbin(res):
    df = _prep_volcano(res)
    fig, ax = plt.subplots(figsize=(8, 7))
    hb = ax.hexbin(df["log2FoldChange"], df["nlp"], gridsize=55,
                   cmap="mako_r", mincnt=1, bins="log", linewidths=0.1)
    cb = fig.colorbar(hb, ax=ax, shrink=0.7)
    cb.set_label("densidade de genes (log)")
    ax.axhline(-np.log10(C.PADJ_THRESHOLD), ls="--", c="grey", lw=0.7)
    ax.axvline(C.LFC_THRESHOLD, ls="--", c="grey", lw=0.7)
    ax.axvline(-C.LFC_THRESHOLD, ls="--", c="grey", lw=0.7)
    _highlight(ax, df)
    _add_count_legend(ax, df, loc="upper left")
    ax.set_xlabel("log2 Fold Change (tumor / normal)")
    ax.set_ylabel("-log10 (padj)")
    ax.set_title("Volcano - densidade (hexbin)")
    fig.tight_layout()
    out = C.FIGURES / "volcano_hexbin.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f">> {out.name}")


def volcano_marginal(res):
    df = _prep_volcano(res)
    up = (df["padj"] < C.PADJ_THRESHOLD) & (df["log2FoldChange"] >= C.LFC_THRESHOLD)
    down = (df["padj"] < C.PADJ_THRESHOLD) & (df["log2FoldChange"] <= -C.LFC_THRESHOLD)
    ns = ~(up | down)

    fig = plt.figure(figsize=(8.5, 8))
    gs = GridSpec(4, 4, figure=fig, hspace=0.05, wspace=0.05)
    ax = fig.add_subplot(gs[1:4, 0:3])
    ax_top = fig.add_subplot(gs[0, 0:3], sharex=ax)
    ax_right = fig.add_subplot(gs[1:4, 3], sharey=ax)

    ax.scatter(df.loc[ns, "log2FoldChange"], df.loc[ns, "nlp"], s=7,
               c="#d9d9d9", alpha=0.6, linewidths=0)
    ax.scatter(df.loc[up, "log2FoldChange"], df.loc[up, "nlp"], s=10,
               c=TUMOR, alpha=0.8, linewidths=0)
    ax.scatter(df.loc[down, "log2FoldChange"], df.loc[down, "nlp"], s=10,
               c=NORMAL, alpha=0.8, linewidths=0)
    _highlight(ax, df)
    _add_count_legend(ax, df, loc="upper left")
    ax.axhline(-np.log10(C.PADJ_THRESHOLD), ls="--", c="grey", lw=0.7)
    ax.axvline(C.LFC_THRESHOLD, ls="--", c="grey", lw=0.7)
    ax.axvline(-C.LFC_THRESHOLD, ls="--", c="grey", lw=0.7)
    ax.set_xlabel("log2 Fold Change (tumor / normal)")
    ax.set_ylabel("-log10 (padj)")

    ax_top.hist(df["log2FoldChange"], bins=60, color="#9aa0a6")
    ax_top.axis("off")
    ax_right.hist(df["nlp"], bins=60, orientation="horizontal", color="#9aa0a6")
    ax_right.axis("off")
    ax_top.set_title("Volcano com distribuicoes marginais")

    out = C.FIGURES / "volcano_marginal.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f">> {out.name}")


def volcano_editorial(res):
    df = _prep_volcano(res)
    up = (df["padj"] < C.PADJ_THRESHOLD) & (df["log2FoldChange"] >= C.LFC_THRESHOLD)
    down = (df["padj"] < C.PADJ_THRESHOLD) & (df["log2FoldChange"] <= -C.LFC_THRESHOLD)
    ns = ~(up | down)

    fig, ax = plt.subplots(figsize=(8.5, 7))
    ax.set_facecolor("#fafafa")
    ax.scatter(df.loc[ns, "log2FoldChange"], df.loc[ns, "nlp"], s=6,
               c="#e0e0e0", alpha=0.7, linewidths=0)
    ax.scatter(df.loc[up, "log2FoldChange"], df.loc[up, "nlp"], s=14,
               c=TUMOR, alpha=0.85, linewidths=0)
    ax.scatter(df.loc[down, "log2FoldChange"], df.loc[down, "nlp"], s=14,
               c=NORMAL, alpha=0.85, linewidths=0)
    _highlight(ax, df)
    _add_count_legend(ax, df, loc="upper center")
    ax.axhline(-np.log10(C.PADJ_THRESHOLD), ls=":", c="#999", lw=1)
    ax.axvline(C.LFC_THRESHOLD, ls=":", c="#999", lw=1)
    ax.axvline(-C.LFC_THRESHOLD, ls=":", c="#999", lw=1)
    ax.set_xlabel("log2 Fold Change (tumor / normal)")
    ax.set_ylabel("-log10 (padj)")
    ax.set_title("Volcano editorial")
    fig.tight_layout()
    out = C.FIGURES / "volcano_editorial.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f">> {out.name}")


# ============================= HEATMAP ALTS ==================================
def _top_genes(res, n):
    top = res.dropna(subset=["padj"]).head(n).copy()
    top["label"] = top["gene_name"].fillna(pd.Series(top.index, index=top.index))
    return top


def _group_means(normed, meta, gene_ids):
    logm = np.log2(normed.loc[normed.index.intersection(gene_ids)] + 1)
    cond = meta["condition"]
    means = {}
    for label in ("tumor", "normal"):
        cols = cond.index[cond == label]
        means[label] = logm[cols].mean(axis=1)
    return logm, pd.DataFrame(means)


def heat_clustered(res, normed, meta):
    top = _top_genes(res, C.TOP_HEATMAP_GENES)
    mat = normed.loc[normed.index.intersection(top.index)]
    labels = top["label"].reindex(mat.index)
    logm = np.log2(mat + 1)
    z = logm.sub(logm.mean(axis=1), axis=0).div(logm.std(axis=1) + 1e-9, axis=0)
    z.index = labels.values
    col_colors = meta.loc[z.columns, "condition"].map(PALETTE)

    g = sns.clustermap(z, cmap="vlag", center=0, vmin=-2.5, vmax=2.5,
                       col_colors=col_colors.values, xticklabels=False,
                       yticklabels=True, figsize=(10, 10),
                       dendrogram_ratio=(0.12, 0.08),
                       cbar_pos=(0.02, 0.82, 0.03, 0.12))
    g.ax_heatmap.set_xlabel("amostras (vermelho=tumor, verde=normal)")
    g.ax_heatmap.tick_params(axis="y", labelsize=8)
    g.fig.suptitle("Heatmap clusterizado + dendrograma", y=1.01,
                   fontsize=14, fontweight="bold")
    out = C.FIGURES / "heat_clustered.png"
    g.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(g.fig)
    print(f">> {out.name}")


def heat_bubble(res, normed, meta):
    top = _top_genes(res, 20)
    _, gm = _group_means(normed, meta, top.index)
    gm = gm.reindex(top.index).dropna()
    labels = top["label"].reindex(gm.index)
    lfc = top["log2FoldChange"].reindex(gm.index)

    fig, ax = plt.subplots(figsize=(7, 10))
    y = np.arange(len(gm))[::-1]
    norm = plt.Normalize(-abs(lfc).max(), abs(lfc).max())
    cmap = plt.cm.RdBu_r
    for xi, cond in enumerate(["normal", "tumor"]):
        sizes = (gm[cond].values + 1) * 30
        ax.scatter([xi] * len(gm), y, s=sizes,
                   c=cmap(norm(lfc.values)), edgecolors="black",
                   linewidths=0.5, alpha=0.9)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["normal", "tumor"])
    ax.set_yticks(y)
    ax.set_yticklabels(labels.values, fontsize=8)
    ax.set_xlim(-0.5, 1.5)
    ax.set_title("Bubble matrix\n(tamanho = expressao media, cor = log2FC)")
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=norm)
    fig.colorbar(sm, ax=ax, shrink=0.5, label="log2 Fold Change")
    fig.tight_layout()
    out = C.FIGURES / "heat_bubble.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f">> {out.name}")


def heat_ridgeline(res, normed, meta):
    top = _top_genes(res, 12)
    cond = meta["condition"]
    logm = np.log2(normed.loc[normed.index.intersection(top.index)] + 1)
    genes = [g for g in top.index if g in logm.index]
    labels = top["label"]

    fig, ax = plt.subplots(figsize=(9, 10))
    offset = 1.3
    xmin = logm.values.min()
    xmax = logm.values.max()
    grid = np.linspace(xmin, xmax, 200)

    for i, gid in enumerate(genes[::-1]):
        base = i * offset
        for label in ("normal", "tumor"):
            vals = logm.loc[gid, cond.index[cond == label]].values
            if len(vals) < 2 or np.std(vals) == 0 or not HAS_KDE:
                continue
            try:
                kde = gaussian_kde(vals)
                dens = kde(grid)
            except Exception:
                continue
            dens = dens / dens.max() * (offset * 0.9)
            ax.fill_between(grid, base, base + dens, color=PALETTE[label],
                            alpha=0.55, linewidth=0.8, edgecolor="white")
        ax.text(xmin, base + 0.1, labels.get(gid, gid), fontsize=9,
                fontweight="bold", va="bottom")

    handles = [plt.Rectangle((0, 0), 1, 1, color=PALETTE[k]) for k in PALETTE]
    ax.legend(handles, list(PALETTE.keys()), frameon=False, loc="upper right")
    ax.set_yticks([])
    ax.set_xlabel("expressao log2(norm+1)")
    ax.set_title("Ridgeline - distribuicoes por gene (tumor vs normal)")
    ax.spines["left"].set_visible(False)
    fig.tight_layout()
    out = C.FIGURES / "heat_ridgeline.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f">> {out.name}")


def heat_dumbbell(res, normed, meta):
    sig = res.dropna(subset=["padj"])
    sig = sig[sig["padj"] < C.PADJ_THRESHOLD]
    top = pd.concat([sig.nlargest(8, "log2FoldChange"),
                     sig.nsmallest(8, "log2FoldChange")])
    _, gm = _group_means(normed, meta, top.index)
    gm = gm.reindex(top.index).dropna()
    top = top.reindex(gm.index)
    order = top.sort_values("log2FoldChange").index
    gm = gm.reindex(order)
    labels = top["gene_name"].reindex(order).fillna(
        pd.Series(order, index=order))

    fig, ax = plt.subplots(figsize=(8.5, 9))
    y = np.arange(len(gm))
    for yi, gid in zip(y, gm.index):
        ax.plot([gm.loc[gid, "normal"], gm.loc[gid, "tumor"]], [yi, yi],
                color="#bbbbbb", lw=2, zorder=1)
    ax.scatter(gm["normal"], y, s=80, color=NORMAL, label="normal", zorder=2)
    ax.scatter(gm["tumor"], y, s=80, color=TUMOR, label="tumor", zorder=2)
    ax.set_yticks(y)
    ax.set_yticklabels(labels.values, fontsize=9)
    ax.set_xlabel("expressao media log2(norm+1)")
    ax.set_title("Dumbbell - top genes (tumor vs normal)")
    ax.legend(frameon=False, loc="lower right")
    fig.tight_layout()
    out = C.FIGURES / "heat_dumbbell.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f">> {out.name}")


def main():
    res, normed, meta = load()
    print(">> Gerando volcanos...")
    volcano_hexbin(res)
    volcano_marginal(res)
    volcano_editorial(res)
    print(">> Gerando alternativas de heatmap...")
    heat_clustered(res, normed, meta)
    heat_bubble(res, normed, meta)
    heat_ridgeline(res, normed, meta)
    heat_dumbbell(res, normed, meta)
    print(">> Pronto. Abra a pasta figures/ e compare.")


if __name__ == "__main__":
    main()
