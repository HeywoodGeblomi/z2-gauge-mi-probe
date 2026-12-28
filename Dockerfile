FROM python:3.13.5-slim@sha256:4c2cf9917bd1cbacc5e9b07320025bdb7cdf2df7b0ceaccb55e9dd7e30987419

LABEL org.opencontainers.image.title="mutual-info-probe" \
      org.opencontainers.image.version="0.1" \
      org.opencontainers.image.description="Vacuum mutual information on a finite Z2 lattice gauge ladder"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    MPLBACKEND=Agg \
    MPLCONFIGDIR=/tmp/matplotlib \
    OPENBLAS_NUM_THREADS=1 \
    OMP_NUM_THREADS=1 \
    MKL_NUM_THREADS=1 \
    PYTHON=python

WORKDIR /app

COPY requirements.txt ./
RUN pip install --no-cache-dir --only-binary=:all: -r requirements.txt \
    && useradd --create-home --uid 10001 probe

COPY --chown=probe:probe probe.py run.sh verify.py reference_results.json ./
RUN chmod 0755 /app/run.sh && chown probe:probe /app

USER probe

CMD ["python", "probe.py"]
