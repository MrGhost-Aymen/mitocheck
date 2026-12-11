FROM python:3.11-slim

# BLAST+ for the tblastn recheck; a compiler to build miniprot
RUN apt-get update \
 && apt-get install -y --no-install-recommends ncbi-blast+ build-essential zlib1g-dev git ca-certificates \
 && rm -rf /var/lib/apt/lists/*

# miniprot 0.18, the version used for the atlas
RUN git clone --depth 1 --branch v0.18 https://github.com/lh3/miniprot.git /opt/miniprot \
 && make -C /opt/miniprot \
 && cp /opt/miniprot/miniprot /usr/local/bin/ \
 && rm -rf /opt/miniprot

# mitocheck at the released version, plus the web interface
RUN pip install --no-cache-dir "mitocheck @ git+https://github.com/MrGhost-Aymen/mitocheck@v0.1.0" "gradio==6.33.0"

# Hugging Face Spaces run the container as user 1000
RUN useradd -m -u 1000 user
USER user
ENV HOME=/home/user PATH=/home/user/.local/bin:$PATH GRADIO_ANALYTICS_ENABLED=False
WORKDIR /home/user/app
COPY --chown=user app.py example_NC_001660.1.gb ./

EXPOSE 7860
CMD ["python", "app.py"]
