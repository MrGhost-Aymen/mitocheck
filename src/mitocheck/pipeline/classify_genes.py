#!/usr/bin/env python3
"""
classify_genes.py
=================

Step 4: give every gene in every genome one status by comparing what the
submitter annotated (annotation_matrix.tsv, annotation_pseudo.tsv) with what
the sequence search found (search_hits.tsv).

Statuses
  annotated_intact        annotated, and the search finds a full, intact copy
  annotated_disrupted     annotated, but the copy found has frameshifts or stops
  annotated_partial       annotated, but only part of the gene is found
  annotated_unsupported   annotated, but nothing convincing is found (mislabel?)
  annotated_pseudogene    annotated as /pseudo only
  annotated_gene_only     a 'gene' feature (not /pseudo) but no CDS, and the search finds an intact copy
  missed_by_annotation    NOT annotated, but a full intact copy is found
  unannotated_pseudogene  NOT annotated; a disrupted copy is found
  unannotated_fragment    NOT annotated; only part of the gene is found
  absent                  NOT annotated and nothing convincing is found
  annotated_plastid_derived  annotated as a mitochondrial gene, but the locus fits
                          a plastid protein better (plastid DNA in the mitogenome)
  plastid_derived         NOT annotated; the only copy found is plastid-derived

genome_quality.tsv scores each genome on 24 core genes that land-plant
mitogenomes almost never lose; records that hold only part of a genome (one
chromosome of a multi-chromosome mitogenome) are flagged "incomplete", and
step 5 treats their missing genes as unknown rather than lost. Borderline
genomes are flagged "check" for a look by hand (parasites such as Viscum
really have lost core genes).

Hornworts, ferns and lycophytes edit U-to-C, which removes genomic stop
codons, so in those lineages in-frame stops alone do not make a gene
"disrupted" (frameshifts still do).

Thresholds are starting values from the project plan; tune them on the
gold-standard genomes.

  python scripts/classify_genes.py --processed data/processed/mito_embryophyta_refseq
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

# Genes kept in essentially every land-plant mitogenome; used to judge whether a
# record holds the whole genome or only part of it (one chromosome of several)
CORE_GENES = ["atp1", "atp4", "atp6", "atp8", "atp9", "ccmB", "ccmC", "ccmFc", "ccmFn", "cob",
              "cox1", "cox2", "cox3", "matR", "mttB", "nad1", "nad2", "nad3", "nad4", "nad4L",
              "nad5", "nad6", "nad7", "nad9"]
ORDER_EDITS_U_TO_C = re.compile(r"cerot", re.I)  # hornwort orders: Anthocerotales, Dendrocerotales ...
GROUPS_EDIT_U_TO_C = {"fern_lycophyte"}


def read_tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--processed", required=True, help="Folder with annotation_matrix.tsv, annotation_pseudo.tsv")
    ap.add_argument("--hits", help="search_hits.tsv (default: <processed>/search_hits.tsv)")
    ap.add_argument("--min-cov-intact", type=float, default=0.80)
    ap.add_argument("--min-cov-partial", type=float, default=0.30)
    ap.add_argument("--min-pos", type=float, default=0.45, help="Minimum positives/aligned for a convincing hit")
    ap.add_argument("--fs-noise-rate", type=float, default=0.50,
                    help="If at least this fraction of annotated full-length copies of a gene show a frameshift "
                         "in the alignment, one frameshift is tolerated for that gene")
    ap.add_argument("--min-core", type=int, default=14,
                    help="Genomes with fewer of the 24 core genes found are flagged incomplete")
    ap.add_argument("--min-core-small", type=int, default=18,
                    help="...and genomes shorter than --small-genome-bp with fewer than this many")
    ap.add_argument("--small-genome-bp", type=int, default=300000)
    ap.add_argument("--min-plastid-frac", type=float, default=0.5,
                    help="Locus share fitted better by plastid decoys to call it plastid-derived")
    ap.add_argument("--fs-tolerate", nargs="*", default=None,
                    help="Genes in which one frameshift is alignment noise. Default: learned from the data "
                         "(needs >= 5 annotated copies per gene); give a list to fix it, e.g. for one genome")
    ap.add_argument("--gene-min-cov", default="",
                    help="Per-gene full-length coverage cut, e.g. rps12:0.55 (trans-spliced: exon 1 is often missed)")
    ap.add_argument("--core-genes", nargs="*", default=None,
                    help="Genes used to judge completeness (default: the 24 mitochondrial core genes)")
    ap.add_argument("--min-refs-missed", type=int, default=2,
                    help="Reference proteins (>=50%% coverage) needed to call missed_by_annotation")
    args = ap.parse_args(argv)
    gene_min_cov = {k: float(v) for k, v in (x.split(":") for x in args.gene_min_cov.split(",") if x)}
    core_genes = args.core_genes if args.core_genes else CORE_GENES

    proc = Path(args.processed)
    hits_path = Path(args.hits) if args.hits else proc / "search_hits.tsv"
    ann = read_tsv(proc / "annotation_matrix.tsv")
    pse = {r["genome_id"]: r for r in read_tsv(proc / "annotation_pseudo.tsv")}
    gonly_path = proc / "annotation_gene_only.tsv"
    gonly = {r["genome_id"]: r for r in read_tsv(gonly_path)} if gonly_path.exists() else {}
    hits = defaultdict(dict)
    for h in read_tsv(hits_path):
        hits[h["genome_id"]][h["gene"]] = h

    meta_cols = ["genome_id", "organism", "taxid", "group", "order", "family", "source_db",
                 "n_parts", "total_length_bp", "update_date", "accessions"]
    genes = [c for c in ann[0].keys() if c not in meta_cols]

    # ---- self-calibration: how often does an ANNOTATED, full-length copy of each gene
    # show a frameshift in the alignment? Where that is common (introns, trans-splicing,
    # tiny exons: nad5, rps10, mttB ...), one frameshift is alignment noise, not damage.
    fs_seen, fs_n = Counter(), Counter()
    for a in ann:
        for g in genes:
            h = hits.get(a["genome_id"], {}).get(g)
            if h and int(a[g]) > 0 and float(h["cov"]) >= 0.7 and float(h["pos"]) >= args.min_pos:
                fs_n[g] += 1
                fs_seen[g] += int(h.get("fs_core", h["fs"])) > 0
    fs_rate = {g: (fs_seen[g] / fs_n[g] if fs_n[g] >= 5 else 0.0) for g in genes}
    fs_tolerance = {g: 1 if fs_rate[g] >= args.fs_noise_rate else 0 for g in genes}
    if args.fs_tolerate is not None:
        fs_tolerance = {g: 1 if g in set(args.fs_tolerate) else 0 for g in genes}

    long_rows, wide_rows = [], []
    audit = Counter()
    per_gene = defaultdict(Counter)
    for a in ann:
        gid = a["genome_id"]
        if gid not in hits:
            continue  # not searched yet
        edit_tolerant = a["group"] in GROUPS_EDIT_U_TO_C or bool(ORDER_EDITS_U_TO_C.search(a["order"]))
        wide = {c: a[c] for c in meta_cols}
        for g in genes:
            h = hits[gid].get(g)
            n_ann = int(a[g])
            n_pse = int(pse.get(gid, {}).get(g, 0) or 0)
            cov = float(h["cov"]) if h else 0.0
            pos = float(h["pos"]) if h else 0.0
            fs = int(h.get("fs_core", h["fs"])) if h else 0   # core of the protein only
            st = int(h.get("st_core", h["st"])) if h else 0
            nref = int(h["n_refs_50"]) if h else 0
            convincing = pos >= args.min_pos
            disrupted = fs > fs_tolerance[g] or (st > 0 and not edit_tolerant)
            cut = gene_min_cov.get(g, args.min_cov_intact)
            full = convincing and cov >= cut
            partial = convincing and args.min_cov_partial <= cov < cut

            ptd = float(h.get("plastid_like_frac", 0) or 0) >= args.min_plastid_frac if h else False
            if ptd and (full or partial):
                status = "annotated_plastid_derived" if n_ann > 0 else "plastid_derived"
            elif n_ann > 0:
                if full and not disrupted:
                    status = "annotated_intact"
                elif (full or partial) and disrupted:
                    status = "annotated_disrupted"
                elif partial:
                    status = "annotated_partial"
                else:
                    status = "annotated_unsupported"
            elif n_pse > 0:
                status = "annotated_pseudogene"
            elif int(gonly.get(gid, {}).get(g, 0) or 0) > 0 and full and not disrupted:
                status = "annotated_gene_only"  # 'gene' feature but no CDS: incomplete annotation
            else:
                if full and not disrupted and nref >= args.min_refs_missed:
                    status = "missed_by_annotation"
                elif (full or (partial and cov >= 0.5)) and disrupted:
                    status = "unannotated_pseudogene"
                elif partial or (full and nref < args.min_refs_missed):
                    status = "unannotated_fragment"
                else:
                    status = "absent"

            long_rows.append({
                "genome_id": gid, "organism": a["organism"], "group": a["group"], "order": a["order"],
                "family": a["family"], "gene": g, "status": status, "n_annotated": n_ann, "n_annotated_pseudo": n_pse,
                "cov": f"{cov:.3f}", "pos": f"{pos:.3f}", "fs": fs, "st": st, "n_refs_50": nref,
                "stops_may_be_edited": "yes" if edit_tolerant else "no",
                "frameshifts_tolerated": fs_tolerance[g],
                "plastid_like_frac": h.get("plastid_like_frac", "") if h else "",
                "best_ref": h["best_ref"] if h else "", "loci": h["loci"] if h else "",
            })
            wide[g] = status
            audit[(gid, status)] += 1
            per_gene[g][status] += 1
        wide_rows.append(wide)

    if not long_rows:
        sys.exit(f"No genome in {hits_path} matches the annotation matrix; run search_genes.py first.")

    with open(proc / "gene_status.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(long_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(long_rows)
    with open(proc / "status_matrix.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=meta_cols + genes, delimiter="\t")
        w.writeheader()
        w.writerows(wide_rows)

    statuses = ["annotated_intact", "annotated_disrupted", "annotated_partial", "annotated_unsupported",
                "annotated_pseudogene", "annotated_gene_only", "missed_by_annotation", "unannotated_pseudogene",
                "unannotated_fragment", "absent", "annotated_plastid_derived", "plastid_derived"]
    with open(proc / "audit_per_genome.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["genome_id", "organism", "group", "order"] + statuses)
        for a in ann:
            if a["genome_id"] in hits:
                w.writerow([a["genome_id"], a["organism"], a["group"], a["order"]]
                           + [audit[(a["genome_id"], s)] for s in statuses])
    with open(proc / "audit_per_gene.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene"] + statuses + ["annotated_copies_with_frameshift", "frameshifts_tolerated"])
        for g in genes:
            w.writerow([g] + [per_gene[g][s] for s in statuses] + [f"{fs_rate[g]:.2f}", fs_tolerance[g]])

    # ---- genome completeness from the core genes (any copy found, pseudogenes included)
    st_by = defaultdict(dict)
    for r in long_rows:
        st_by[r["genome_id"]][r["gene"]] = r["status"]
    n_incomplete = 0
    with open(proc / "genome_quality.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["genome_id", "organism", "group", "order", "family", "total_length_bp", "n_parts",
                    "core_found", "core_total", "core_missing", "completeness"])
        for a in ann:
            gid = a["genome_id"]
            if gid not in st_by:
                continue
            missing = [c for c in core_genes if c in st_by[gid] and st_by[gid][c] == "absent"]
            found = len(core_genes) - len(missing)
            length = int(a["total_length_bp"] or 0)
            if found < args.min_core or (found < args.min_core_small and length < args.small_genome_bp):
                flag = "incomplete"
                n_incomplete += 1
            elif found < len(core_genes) - 2:
                flag = "check"
            else:
                flag = "complete"
            w.writerow([gid, a["organism"], a["group"], a["order"], a["family"], length, a["n_parts"],
                        found, len(core_genes), ",".join(missing), flag])

    tot = Counter(r["status"] for r in long_rows)
    n_gen = len(wide_rows)
    print(f"Classified {n_gen} genomes x {len(genes)} genes", file=sys.stderr)
    for s in statuses:
        print(f"  {s:24s} {tot[s]}", file=sys.stderr)
    missed_genomes = sum(1 for wr in wide_rows if "missed_by_annotation" in wr.values())
    print(f"Genomes with at least one gene missed by annotation: {missed_genomes}/{n_gen}", file=sys.stderr)
    print(f"Genomes flagged incomplete (see genome_quality.tsv): {n_incomplete}/{n_gen}", file=sys.stderr)


if __name__ == "__main__":
    main()
