# Changelog

## 0.2.0 (2026-12-13)

Plastid mode.

- `mitocheck run --organelle plastid` checks 85 plastid protein-coding genes against 850 plastid reference proteins
- plastid gene aliases and a product-name map for records whose CDS carry no gene name
- plastid expectations (group, order, family) from the verified atlas of 14,048 land-plant plastomes
- every plastid absence is rechecked with tblastn; annotated disrupted and unsupported calls get their own verdicts
- per-gene coverage cut-offs (rps12, split across trans-spliced exons) and a profile-specific core-gene list
- mitochondrial mode (the default) is unchanged: same calls on the test genomes as 0.1.0

## 0.1.0 (2026-12-11)

First release.

- `mitocheck run` for annotated GenBank files and unannotated FASTA assemblies (one file per genome)
- miniprot search of 44 mitochondrial protein-coding genes against 1,069 reference proteins and 425 plastid decoys
- classification of every gene: present, not annotated, misnamed, pseudogene or fragment, plastid-derived, absent
- tblastn recheck of disputed calls when BLAST+ is installed
- translation check of annotated CDS whose alignment shows a frameshift or stop
- comparison with related genomes from the verified atlas of 1,684 land-plant mitogenomes
- outputs: HTML report, findings, calls and summary tables, GFF3 of gene loci
