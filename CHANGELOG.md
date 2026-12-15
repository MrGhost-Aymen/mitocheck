# Changelog

## 0.3.0 (2026-12-15)

Two new checks, found while validating the atlases against documented gene losses.

- Remnant check: an annotated copy that aligns over less than 70% of the protein, in a gene that at most a
  quarter of related genomes keep, is reported as a likely remnant of a lost gene (CHECK). Example: the short
  annotated sdh4 of many grass mitogenomes, a gene lost from all grasses.
- Lineage check (mitochondrial mode): a genome whose genes rarely match reference proteins of its stated
  lineage is reported as possibly misidentified or contaminated (HIGH). The summary gains a lineage_match
  column. Thresholds are the 1st percentile of each lineage in the verified atlas (monocots 15%, eudicots 30%,
  bryophytes 40%); gymnosperms, ferns and early-diverging angiosperms are not judged (too few references).
- Tests for both checks.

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
