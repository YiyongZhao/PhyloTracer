# =============================================================================
# Dockerfile for PhyloTracer
# A toolkit for gene tree rooting, gene duplication identification, ortholog
# retrieval, phylogenetic noise elimination, species hybridization detection,
# and visualization.
# =============================================================================

# Base image pinned to a release tag (not 'latest') so that a rebuild gets the same system.
FROM continuumio/miniconda3:26.7.1-1

LABEL maintainer="Yiyong Zhao <yz3676@cornell.edu>"
LABEL description="PhyloTracer: a toolkit for gene tree rooting, gene duplication identification, ortholog retrieval, phylogenetic noise elimination, species hybridization detection, and visualization."
LABEL version="1.2.0.dev1"
LABEL license="MIT"
LABEL url="https://github.com/YiyongZhao/PhyloTracer"

# Avoid interactive prompts during package installation
ENV DEBIAN_FRONTEND=noninteractive

# Install minimal system dependencies required by Qt/PyQt5 for rendering
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        libgl1 \
        libglib2.0-0 \
        libxrender1 \
        libxext6 \
        libsm6 \
        gcc \
        g++ && \
    apt-get clean && \
    rm -rf /var/lib/apt/lists/*

# Install the pinned conda environment (the versions the tests ran with)
COPY environment.lock.yml /tmp/environment.lock.yml
RUN conda env update -n base --file /tmp/environment.lock.yml && \
    conda clean -afy && \
    rm /tmp/environment.lock.yml

# Copy the project source and install via pip
COPY . /opt/PhyloTracer
# --no-deps: every dependency comes from the pinned environment above
RUN pip install --no-cache-dir --no-deps /opt/PhyloTracer && \
    rm -rf /opt/PhyloTracer && \
    PhyloTracer --version

# Headless rendering — required by ete3/PyQt5 when no display is available
ENV QT_QPA_PLATFORM=offscreen

# Working directory for user data (mount volumes here)
WORKDIR /data

ENTRYPOINT ["PhyloTracer"]
