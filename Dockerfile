FROM python:3.11-slim

# dependencias de sistema minimas para numpy/scipy/matplotlib
RUN apt-get update && apt-get install -y --no-install-recommends \
    build-essential \
 && rm -rf /var/lib/apt/lists/*

WORKDIR /app

COPY requirements.txt .
RUN pip install --no-cache-dir -r requirements.txt

COPY . .

# por padrao roda o pipeline inteiro; resultados ficam em volumes montados
CMD ["python", "run_pipeline.py"]
