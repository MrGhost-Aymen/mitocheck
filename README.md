# mitocheck

[![tests](https://github.com/MrGhost-Aymen/mitocheck/actions/workflows/tests.yml/badge.svg)](https://github.com/MrGhost-Aymen/mitocheck/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25105524.svg)](https://doi.org/10.5281/zenodo.25105524)

Check the protein-coding gene content of plant mitochondrial genomes before you submit them, or before you use
public ones in a comparative study.

mitocheck searches every genome for the 44 mitochondrial protein-coding genes of land plants and compares what it finds
with the annotation and with related genomes. It reports:

- **intact genes that are missing from the annotation**
- **genes annotated under another gene's name**
- **annotated features that look plastid-derived** or have no protein support
- **pseudogenes and fragments**
- **unexpected absences**: a gene is missing although most related genomes keep it (for example "sdh3 is absent, but 95% of
  62 Lamiales genomes keep it")

It works on annotated GenBank files and on plain FASTA assemblies (then it acts as a light gene-content annotator).

The method and the reference data come from the verified gene-loss atlas of 1,684 land-plant mitogenomes
(Ouamou, in preparation), where it recovered 98.5–100% of planted annotation and sequence errors.

## Install

```bash
conda install -c bioconda miniprot blast   # BLAST+ is optional but recommended
pip install git+https://github.com/MrGhost-Aymen/mitocheck.git
# or, from a downloaded copy of this folder:  pip install .
```

Python 3.9 or newer. Runs on Linux, macOS and Windows Subsystem for Linux.

## Use

```bash
# one or more annotated genomes (one file per genome; multi-chromosome genomes = one multi-record file)
mitocheck run my_genome.gb other_genome.gb -o mitocheck_out

# an unannotated assembly; give the taxonomy so it can be compared with relatives
mitocheck run assembly.fasta -o mitocheck_out --organism "Artemisia herba-alba" \
    --group angiosperm --order Asterales --family Asteraceae

# more threads; skip the tblastn recheck (it runs by default when BLAST+ is installed)
mitocheck run my_genome.gb -o mitocheck_out -t 4 --no-verify
```

A typical genome takes 10–60 s. When BLAST+ is installed, disputed calls are rechecked with tblastn; without it,
a gene annotated under another name is reported as not annotated.

## Output

| File | What it holds |
| --- | --- |
| `mitocheck_report.html` | One page per genome: a colour-coded grid of the 44 genes and a list of findings |
| `mitocheck_issues.tsv` | Every finding, HIGH first |
| `mitocheck_calls.tsv` | One row per gene and genome: status, coverage, frameshifts, stops, plastid fraction, locus, and what related genomes keep |
| `mitocheck_summary.tsv` | One row per genome |
| `mitocheck_genes.gff3` | Loci of every gene found, to load in a genome browser or to start an annotation |

### Finding levels

- **HIGH**: very likely an error to fix (a gene not annotated or misnamed, a plastid copy annotated as mitochondrial, or a
  gene missing that ≥90% of related genomes keep)
- **CHECK**: worth a look (an annotated gene whose annotated CDS is a short open reading frame; internal stops in a lineage
  with U-to-C RNA editing; an annotated feature with no protein support)

When the protein alignment of an annotated gene shows a frameshift or stop, mitocheck translates the annotated CDS itself.
A clean full-length reading frame means the alignment break was an artefact (usual at intron and trans-splicing
boundaries) and nothing is reported; a short reading frame is a CHECK; internal stop codons outside editing lineages are
a HIGH finding (a pseudogene annotated as a gene).
- **INFO**: unusual but possibly real (a gene kept that ≤10% of relatives keep)

"Related genomes" are taken at the family level when the atlas has at least 5 genomes of that family, otherwise at the
order, otherwise at the group level (angiosperms, gymnosperms, ferns and lycophytes, bryophytes).

## Limits

- Protein-coding genes only (no tRNA or rRNA genes).
- An intact reading frame is not proof of function: RNA editing, and transfer of a working copy to the nucleus, are not
  tested.
- Reference proteins are dominated by angiosperms; very divergent bryophyte genes are found less reliably.

## Example

`examples/example_report/` holds the report for three genomes: *Marchantia paleacea* (NC_001660.1), *Artemisia herba-alba*
(PZ868105.1) and *Quercus bumelioides* (PZ868106.1). For *Marchantia* it finds *matR* present but not annotated, and
*rpl10* and *ccmFn* annotated as orf168 and ccmF.

## Test

```bash
python -m pytest tests/     # needs miniprot on PATH
```

## Citation

If you use mitocheck, please cite the software and the atlas paper it is based on:

- Ouamou A. mitocheck: check the protein-gene content and annotation of plant mitochondrial genomes (version 0.1.0).
  Zenodo. https://doi.org/10.5281/zenodo.25105524
- Ouamou A. Annotation errors and incomplete records inflate gene loss in plant mitochondrial genomes: a verified atlas
  of 1,684 land-plant mitogenomes. In preparation.

## Licence

MIT
