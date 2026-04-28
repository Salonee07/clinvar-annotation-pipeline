FROM python:3.9-slim

LABEL maintainer="Your Name"
LABEL description="VCF ACMG Variant Classification Pipeline"

RUN apt-get update && apt-get install -y \
    wget \
    curl \
    git \
    bzip2 \
    ca-certificates \
    && rm -rf /var/lib/apt/lists/*

RUN pip install --no-cache-dir \
    pandas>=1.5.0 \
    numpy>=1.21.0 \
    pysam>=0.19.0 \
    Biopython>=1.80 \
    pytest>=7.0.0

WORKDIR /app

COPY . /app

ENV PYTHONPATH=/app

CMD ["python3", "-m", "http.server", "8000", "--directory", "website"]
