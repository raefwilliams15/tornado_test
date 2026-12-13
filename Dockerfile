# TornadoTrace image: Python + pinned packages + the tornadotrace code and event configs.
# The same image runs every pipeline stage; the Kubernetes Job picks the stage via its command.
FROM python:3.13-slim

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    MPLCONFIGDIR=/tmp/matplotlib \
    AWS_NO_SIGN_REQUEST=YES

# rasterio's bundled GDAL needs libexpat, which the slim base image lacks
RUN apt-get update && apt-get install -y --no-install-recommends libexpat1 \
    && rm -rf /var/lib/apt/lists/*

WORKDIR /opt/tornadotrace
COPY requirements.txt .
RUN pip install -r requirements.txt

COPY pyproject.toml .
COPY src ./src
COPY tests ./tests
COPY configs ./configs
RUN pip install --no-deps . && python -m pytest -q tests

# Data and outputs live on the mounted volume (Kubernetes) or a bind mount (local docker run).
WORKDIR /work
CMD ["python", "-m", "tornadotrace.pipeline", "--help"]
