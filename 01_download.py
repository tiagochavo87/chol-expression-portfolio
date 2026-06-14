"""
01_download.py
Consulta a API do GDC, lista os arquivos de contagem (STAR - Counts) do
TCGA-CHOL, baixa cada um e monta a tabela de metadados (tumor vs normal).

Roda offline depois de baixado: pula arquivos que ja existem em data/raw/.
"""
import json
import sys

import pandas as pd
import requests

import config as C


def query_files() -> list[dict]:
    """Retorna a lista de arquivos abertos de expressao do TCGA-CHOL."""
    filters = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id",
                                     "value": [C.PROJECT_ID]}},
            {"op": "in", "content": {"field": "data_category",
                                     "value": [C.DATA_CATEGORY]}},
            {"op": "in", "content": {"field": "data_type",
                                     "value": [C.DATA_TYPE]}},
            {"op": "in", "content": {"field": "analysis.workflow_type",
                                     "value": [C.WORKFLOW]}},
            {"op": "in", "content": {"field": "access", "value": ["open"]}},
        ],
    }
    params = {
        "filters": json.dumps(filters),
        "fields": ",".join([
            "file_id",
            "file_name",
            "cases.samples.sample_type",
            "cases.samples.submitter_id",
        ]),
        "format": "JSON",
        "size": "2000",
    }
    r = requests.get(C.GDC_FILES, params=params, timeout=120)
    r.raise_for_status()
    return r.json()["data"]["hits"]


def build_metadata(hits: list[dict]) -> pd.DataFrame:
    """Extrai file_id, barcode e condicao (tumor/normal) de cada arquivo."""
    rows = []
    for h in hits:
        sample = h["cases"][0]["samples"][0]
        sample_type = sample["sample_type"]
        condition = C.SAMPLE_TYPE_MAP.get(sample_type)
        if condition is None:
            continue  # ignora recorrente, metastatico, etc.
        rows.append({
            "file_id": h["file_id"],
            "file_name": h["file_name"],
            "barcode": sample["submitter_id"],
            "sample_type": sample_type,
            "condition": condition,
        })
    meta = pd.DataFrame(rows).set_index("file_id")
    return meta


def download_file(file_id: str) -> None:
    """Baixa um arquivo de contagem por file_id (pula se ja existe)."""
    dest = C.DATA_RAW / f"{file_id}.tsv"
    if dest.exists() and dest.stat().st_size > 0:
        return
    url = f"{C.GDC_DATA}/{file_id}"
    with requests.get(url, stream=True, timeout=300) as r:
        r.raise_for_status()
        with open(dest, "wb") as f:
            for chunk in r.iter_content(chunk_size=8192):
                f.write(chunk)


def main() -> None:
    print(">> Consultando GDC...")
    hits = query_files()
    meta = build_metadata(hits)

    n_tumor = (meta["condition"] == "tumor").sum()
    n_normal = (meta["condition"] == "normal").sum()
    print(f">> Encontrados: {n_tumor} tumores, {n_normal} normais "
          f"(total {len(meta)} arquivos).")
    if n_normal < 3 or n_tumor < 3:
        print("!! Poucas amostras em algum grupo. Confira antes de seguir.",
              file=sys.stderr)

    meta.to_csv(C.METADATA_CSV)
    print(f">> Metadados salvos em {C.METADATA_CSV}")

    print(">> Baixando arquivos de contagem...")
    for i, file_id in enumerate(meta.index, 1):
        download_file(file_id)
        print(f"   [{i}/{len(meta)}] {file_id}")
    print(">> Download concluido.")


if __name__ == "__main__":
    main()
