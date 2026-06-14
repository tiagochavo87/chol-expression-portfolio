"""
02_build_matrix.py  (versao robusta)
Le cada arquivo STAR-Counts baixado, ignorando a linha de comentario do topo
(ex.: '# gene-model: ...') e detectando gzip se for o caso. Descarta as
linhas-resumo (N_*), usa a coluna 'unstranded' como contagem bruta e monta
a matriz genes x amostras. Tambem salva o mapa gene_id -> gene_name.
"""
import gzip
from io import StringIO

import pandas as pd

import config as C

USE_COUNT_COLUMN = "unstranded"


def _is_gzip(path) -> bool:
    """Detecta gzip pelos magic bytes."""
    with open(path, "rb") as fh:
        return fh.read(2) == b"\x1f\x8b"


def _read_star_tsv(file_id: str) -> pd.DataFrame:
    """Le o arquivo do GDC localizando a linha de cabecalho ('gene_id')."""
    path = C.DATA_RAW / f"{file_id}.tsv"
    opener = gzip.open if _is_gzip(path) else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        lines = fh.readlines()

    # encontra a linha que comeca com 'gene_id' (pula comentarios do topo)
    header_idx = None
    for i, line in enumerate(lines):
        if line.startswith("gene_id"):
            header_idx = i
            break
    if header_idx is None:
        raise ValueError(
            f"Cabecalho 'gene_id' nao encontrado em {path}. "
            f"Primeiras linhas: {lines[:3]}"
        )

    return pd.read_csv(StringIO("".join(lines[header_idx:])), sep="\t")


def read_counts_file(file_id: str) -> pd.Series:
    df = _read_star_tsv(file_id)
    df = df[~df["gene_id"].astype(str).str.startswith("N_")].copy()
    s = df.set_index("gene_id")[USE_COUNT_COLUMN].astype("int64")
    s.name = file_id
    return s


def gene_name_map(file_id: str) -> pd.DataFrame:
    df = _read_star_tsv(file_id)
    df = df[~df["gene_id"].astype(str).str.startswith("N_")]
    return df[["gene_id", "gene_name"]].drop_duplicates().set_index("gene_id")


def main() -> None:
    meta = pd.read_csv(C.METADATA_CSV, index_col=0)
    file_ids = meta.index.tolist()

    print(f">> Montando matriz de {len(file_ids)} amostras...")
    series = {fid: read_counts_file(fid) for fid in file_ids}
    counts = pd.DataFrame(series).fillna(0).astype("int64")

    counts.to_csv(C.COUNTS_CSV)
    print(f">> Matriz salva: {counts.shape[0]} genes x {counts.shape[1]} amostras")

    gmap = gene_name_map(file_ids[0])
    gmap.to_csv(C.GENE_NAMES_CSV)
    print(f">> Mapa de nomes salvo em {C.GENE_NAMES_CSV}")


if __name__ == "__main__":
    main()
