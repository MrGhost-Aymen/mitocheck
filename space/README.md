---
title: mitocheck
emoji: 🌿
colorFrom: green
colorTo: blue
sdk: docker
app_port: 7860
pinned: false
license: mit
short_description: Check gene content and annotation of plant mitogenomes
---

# mitocheck web app

Web interface for [mitocheck](https://github.com/MrGhost-Aymen/mitocheck): upload plant mitochondrial genomes (GenBank
or FASTA) and get a report of genes that are present but not annotated, misnamed, plastid-derived, pseudogenised or
unexpectedly absent compared with related genomes.

Cite: Ouamou A. mitocheck (version 0.1.0). Zenodo. https://doi.org/10.5281/zenodo.25105524

## Deploying this Space

These files (`README.md`, `Dockerfile`, `app.py`, `example_NC_001660.1.gb`) are the whole Space. See `DEPLOY.md` in
the mitocheck repository.
