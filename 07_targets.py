"""
07_targets.py
Heatmap focado APENAS nos alvos acionaveis do colangiocarcinoma, para
mostrar diretamente FGFR2 (sem padrao = ns) e IDH1/IDH2 (mais baixos no tumor).
Le os resultados ja existentes em results/. Saida: figures/heat_targets.png
"""
import matplotlib
matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

import config as C

TUMOR = "#d1495b"
NORMAL = "#0b7a75"
PALETTE = {"tumor": TUMOR, "normal": NORMAL}

ACTIONABLE = ["FGFR1", "FGFR2", "FGFR3", "IDH1", "IDH2",
              "ERBB2", "KRAS", "BRAF", "BAP1", "PBRM1"]

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 11,
    "axes.titleweight": "bold",
})


def main():
    res = pd.read_csv(C.DESEQ_CSV, index_col=0)
    normed = pd.read_csv(C.NORMED_CSV, index_col=0)
    meta = pd.read_csv(C.METADATA_CSV, index_col=0)
    samples = [s for s in normed.columns if s in meta.index]
    normed, meta = normed[samples], meta.loc[samples]
    cond = meta["condition"]

    rows_id, labels = [], []
    for name in ACTIONABLE:
        matches = res.index[res["gene_name"] == name]
        if len(matches) == 0:
            continue
        gid = matches[0]
        if gid not in normed.index:
            continue
        r = res.loc[gid]
        sig = (pd.notna(r["padj"]) and r["padj"] < C.PADJ_THRESHOLD
               and abs(r["log2FoldChange"]) >= C.LFC_THRESHOLD)
        status = "sig" if sig else "ns"
        rows_id.append(gid)
        labels.append(f"{name}  (LFC {r['log2FoldChange']:+.1f}, {status})")

    mat = normed.loc[rows_id]
    logm = np.log2(mat + 1)
    z = logm.sub(logm.mean(axis=1), axis=0).div(logm.std(axis=1) + 1e-9, axis=0)
    z.index = labels

    # ordena amostras: normais primeiro, depois tumores
    order = cond.sort_values().index
    z = z[order]
    n_norm = int((cond.loc[order] == "normal").sum())

    fig, ax = plt.subplots(figsize=(12, 5))
    sns.heatmap(z, ax=ax, cmap="vlag", center=0, vmin=-2.5, vmax=2.5,
                xticklabels=False, yticklabels=True,
                cbar_kws={"shrink": 0.6, "label": "z-score"})
    # linha separando normal de tumor
    ax.axvline(n_norm, color="black", lw=1.5)
    ax.text(n_norm / 2, -0.6, "normal", ha="center", color=NORMAL,
            fontweight="bold")
    ax.text(n_norm + (len(order) - n_norm) / 2, -0.6, "tumor", ha="center",
            color=TUMOR, fontweight="bold")
    ax.set_title("Alvos acionaveis do colangiocarcinoma  (tumor vs normal)",
                 fontsize=13)
    ax.set_xlabel(f"amostras  (normal: {n_norm}  |  tumor: {len(order)-n_norm})")
    ax.tick_params(axis="y", labelsize=9, rotation=0)
    fig.tight_layout()

    out = C.FIGURES / "heat_targets.png"
    fig.savefig(out, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f">> {out.name}")


if __name__ == "__main__":
    main()
