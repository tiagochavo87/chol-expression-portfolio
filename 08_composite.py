"""
08_composite.py
Figura composta final, combinando tres paineis ja escolhidos:
  A) Volcano com distribuicoes marginais
  B) Heatmap clusterizado + dendrograma
  C) Alvos acionaveis do colangiocarcinoma (tumor vs normal)

Estrategia: cada painel e renderizado em alta resolucao e depois montado
numa figura unica (necessario porque o clustermap gera figura propria).
Le os resultados ja existentes em results/.
Saida: figures/figure_composite.png
"""
import tempfile
from pathlib import Path

import matplotlib
matplotlib.use("Agg")

import matplotlib.image as mpimg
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
ACTIONABLE = ["FGFR1", "FGFR2", "FGFR3", "IDH1", "IDH2",
              "ERBB2", "KRAS", "BRAF", "BAP1", "PBRM1"]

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


def load():
    res = pd.read_csv(C.DESEQ_CSV, index_col=0)
    normed = pd.read_csv(C.NORMED_CSV, index_col=0)
    meta = pd.read_csv(C.METADATA_CSV, index_col=0)
    samples = [s for s in normed.columns if s in meta.index]
    return res, normed[samples], meta.loc[samples]


def _is_sig(r):
    return (pd.notna(r["padj"]) and r["padj"] < C.PADJ_THRESHOLD
            and abs(r["log2FoldChange"]) >= C.LFC_THRESHOLD)


# ---------------- painel A: volcano marginal ----------------
def render_marginal(res, path):
    df = res.dropna(subset=["padj", "log2FoldChange"]).copy()
    df["nlp"] = -np.log10(df["padj"].clip(lower=1e-300))
    up = (df["padj"] < C.PADJ_THRESHOLD) & (df["log2FoldChange"] >= C.LFC_THRESHOLD)
    down = (df["padj"] < C.PADJ_THRESHOLD) & (df["log2FoldChange"] <= -C.LFC_THRESHOLD)
    ns = ~(up | down)

    fig = plt.figure(figsize=(7.5, 7))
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

    hl = df[df["gene_name"].isin(ACTIONABLE)]
    texts = []
    for _, r in hl.iterrows():
        sig = _is_sig(r)
        edge = "black" if sig else NS_GREY
        texts.append(ax.text(r["log2FoldChange"], r["nlp"],
                             f"{r['gene_name']}{'' if sig else ' (ns)'}",
                             fontsize=10, fontweight="bold" if sig else "normal",
                             color="black" if sig else NS_GREY, zorder=7))
        ax.scatter(r["log2FoldChange"], r["nlp"], s=70, facecolors="none",
                   edgecolors=edge, linewidths=1.6, zorder=6)
    if HAS_ADJUST and texts:
        adjust_text(texts, ax=ax,
                    arrowprops=dict(arrowstyle="-", color=NS_GREY, lw=0.6))

    up_n, down_n = int(up.sum()), int(down.sum())
    handles = [plt.Line2D([], [], marker="o", ls="", color=TUMOR, label=f"up: {up_n}"),
               plt.Line2D([], [], marker="o", ls="", color=NORMAL, label=f"down: {down_n}")]
    ax.legend(handles=handles, frameon=False, loc="upper left", fontsize=9)
    ax.axhline(-np.log10(C.PADJ_THRESHOLD), ls="--", c="grey", lw=0.7)
    ax.axvline(C.LFC_THRESHOLD, ls="--", c="grey", lw=0.7)
    ax.axvline(-C.LFC_THRESHOLD, ls="--", c="grey", lw=0.7)
    ax.set_xlabel("log2 Fold Change (tumor / normal)")
    ax.set_ylabel("-log10 (padj)")
    ax_top.hist(df["log2FoldChange"], bins=60, color="#9aa0a6")
    ax_top.axis("off")
    ax_right.hist(df["nlp"], bins=60, orientation="horizontal", color="#9aa0a6")
    ax_right.axis("off")
    fig.savefig(path, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------- painel B: heatmap clusterizado ----------------
def render_clustered(res, normed, meta, path):
    top = res.dropna(subset=["padj"]).head(C.TOP_HEATMAP_GENES).copy()
    top["label"] = top["gene_name"].fillna(pd.Series(top.index, index=top.index))
    mat = normed.loc[normed.index.intersection(top.index)]
    labels = top["label"].reindex(mat.index)
    logm = np.log2(mat + 1)
    z = logm.sub(logm.mean(axis=1), axis=0).div(logm.std(axis=1) + 1e-9, axis=0)
    z.index = labels.values
    col_colors = meta.loc[z.columns, "condition"].map(PALETTE)

    g = sns.clustermap(z, cmap="vlag", center=0, vmin=-2.5, vmax=2.5,
                       col_colors=col_colors.values, xticklabels=False,
                       yticklabels=True, figsize=(7.5, 7),
                       dendrogram_ratio=(0.14, 0.09),
                       cbar_pos=(0.02, 0.83, 0.03, 0.12))
    g.ax_heatmap.set_xlabel("amostras (vermelho=tumor, verde=normal)")
    g.ax_heatmap.tick_params(axis="y", labelsize=7)
    g.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(g.fig)


# ---------------- painel C: alvos acionaveis ----------------
def render_targets(res, normed, meta, path):
    cond = meta["condition"]
    rows_id, labels = [], []
    for name in ACTIONABLE:
        m = res.index[res["gene_name"] == name]
        if len(m) == 0 or m[0] not in normed.index:
            continue
        gid = m[0]
        r = res.loc[gid]
        status = "sig" if _is_sig(r) else "ns"
        rows_id.append(gid)
        labels.append(f"{name}  (LFC {r['log2FoldChange']:+.1f}, {status})")

    logm = np.log2(normed.loc[rows_id] + 1)
    z = logm.sub(logm.mean(axis=1), axis=0).div(logm.std(axis=1) + 1e-9, axis=0)
    z.index = labels
    order = cond.sort_values().index
    z = z[order]
    n_norm = int((cond.loc[order] == "normal").sum())

    fig, ax = plt.subplots(figsize=(13, 4.5))
    sns.heatmap(z, ax=ax, cmap="vlag", center=0, vmin=-2.5, vmax=2.5,
                xticklabels=False, yticklabels=True,
                cbar_kws={"shrink": 0.6, "label": "z-score"})
    ax.axvline(n_norm, color="black", lw=1.5)
    ax.text(n_norm / 2, -0.5, "normal", ha="center", color=NORMAL, fontweight="bold")
    ax.text(n_norm + (len(order) - n_norm) / 2, -0.5, "tumor", ha="center",
            color=TUMOR, fontweight="bold")
    ax.set_xlabel(f"amostras  (normal: {n_norm}  |  tumor: {len(order)-n_norm})")
    ax.tick_params(axis="y", labelsize=9, rotation=0)
    fig.savefig(path, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------- composicao ----------------
MAIN_TITLE = "Colangiocarcinoma: o que a expressão revela e o que ela esconde"
SUBTITLE = ("Expressão diferencial tumor vs tecido biliar normal  |  TCGA-CHOL  |  "
            "35 tumores e 9 normais  |  dados públicos (GDC)")
PANEL_TITLES = {
    "A": "A. Volcano: 10.774 genes diferencialmente expressos",
    "B": "B. Heatmap clusterizado: as amostras se separam por condição",
    "C": "C. Alvos acionáveis: FGFR2 não muda; IDH1 e IDH2 caem no tumor",
}
CAPTION = (
    "Figura. Análise de expressão diferencial (DESeq2) entre 35 colangiocarcinomas e 9 tecidos biliares "
    "normais do TCGA-CHOL.  (A) Volcano com histogramas marginais (vermelho = aumentado no tumor, "
    "verde = reduzido; alvos ns marcados em cinza).  (B) Heatmap (z-score) dos 30 genes mais significativos "
    "com agrupamento hierárquico; a barra superior indica a condição (vermelho = tumor, verde = normal).  "
    "(C) Expressão dos principais alvos acionáveis (ns = não significativo).  Dados públicos do NCI GDC."
)


def main():
    res, normed, meta = load()
    tmp = Path(tempfile.mkdtemp())
    p_a, p_b, p_c = tmp / "a.png", tmp / "b.png", tmp / "c.png"

    print(">> Renderizando paineis...")
    render_marginal(res, p_a)
    render_clustered(res, normed, meta, p_b)
    render_targets(res, normed, meta, p_c)

    print(">> Montando figura composta...")
    fig = plt.figure(figsize=(15, 14.5))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.5, 0.82],
                  hspace=0.16, wspace=0.08, top=0.88, bottom=0.06,
                  left=0.04, right=0.98)
    cells = {
        "A": (fig.add_subplot(gs[0, 0]), p_a),
        "B": (fig.add_subplot(gs[0, 1]), p_b),
        "C": (fig.add_subplot(gs[1, :]), p_c),
    }
    for letter, (ax, path) in cells.items():
        ax.imshow(mpimg.imread(path), aspect="auto")
        ax.axis("off")
        ax.set_title(PANEL_TITLES[letter], loc="left", fontsize=14,
                     fontweight="bold", pad=8)

    fig.suptitle(MAIN_TITLE, fontsize=20, fontweight="bold", y=0.965)
    fig.text(0.5, 0.915, SUBTITLE, ha="center", fontsize=12, color="#444444")
    fig.text(0.5, 0.035, CAPTION, ha="center", va="top", fontsize=11,
             color="#333333", wrap=True)

    out = C.FIGURES / "figure_composite.png"
    fig.savefig(out, dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f">> Figura composta salva em {out}")


if __name__ == "__main__":
    main()
