"""
run_pipeline.py - layout achatado (todos os arquivos na mesma pasta).
Executa as 4 etapas em ordem.
Uso: python run_pipeline.py
"""
import importlib.util
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # garante que 'config' e as etapas sejam encontradas

STEPS = [
    "01_download.py",
    "02_build_matrix.py",
    "03_deseq.py",
    "04_plots.py",
]


def run_step(filename: str) -> None:
    path = os.path.join(HERE, filename)
    spec = importlib.util.spec_from_file_location(filename[:-3], path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    mod.main()


def main() -> None:
    for name in STEPS:
        print(f"\n===== {name} =====")
        run_step(name)
    print("\n>> Pipeline concluido. Veja results/ e figures/.")


if __name__ == "__main__":
    main()
