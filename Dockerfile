FROM python:3.12-slim

LABEL org.opencontainers.image.title="BAMalyze" \
      org.opencontainers.image.description="Depth & coverage HTML-rapport uit een BAM-bestand + index" \
      org.opencontainers.image.source="https://github.com/zmeel/BAMalyze"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1

WORKDIR /app
COPY requirements.txt .
RUN pip install -r requirements.txt

COPY src ./src
COPY bam_depth_report.py .

# Niet als root draaien; /data is de map waar je BAM/index/BED in mount
RUN useradd --create-home --uid 1000 bamalyze \
 && mkdir /data && chown bamalyze:bamalyze /data
USER bamalyze
WORKDIR /data

ENTRYPOINT ["python", "/app/bam_depth_report.py"]
CMD ["--help"]
