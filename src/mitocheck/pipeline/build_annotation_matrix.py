#!/usr/bin/env python3
"""
build_annotation_matrix.py
==========================

Step 2 of the pipeline: turn the downloaded GenBank records into a
genome x gene table of what the SUBMITTERS annotated (before any checking).

* merges the chromosomes of multi-chromosome genomes (genome_id from the manifest)
* keeps one genome per species (most annotated genes and longest, i.e. all chromosomes,
  then RefSeq, then newest): RefSeq often holds only one chromosome of a multi-chromosome genome
* drops GenBank records that have a RefSeq copy in the same download
* normalises gene names with references/gene_aliases.tsv (orf25 -> atp4, tatC -> mttB ...)
* lists every CDS name it could not recognise, for manual curation (often mislabels)

Outputs (in --outdir)
  annotation_matrix.tsv       genome rows, one column per protein gene:
                              number of annotated, non-pseudo CDS features
                              (>1 can mean split exon features, not only duplication)
  annotation_pseudo.tsv       same shape, pseudogenes (/pseudo CDS, or /pseudo gene feature without CDS)
  annotation_gene_only.tsv    same shape, genes with a 'gene' feature but no CDS (incomplete annotation)
  genomes_selected.tsv        the genomes kept, with metadata
  unrecognized_cds_names.tsv  CDS names not in the alias table, with counts

Standard library only.

  python scripts/build_annotation_matrix.py \
      --manifest data/raw/mito_embryophyta/manifest.tsv \
      --outdir data/processed/mito_embryophyta
"""

from __future__ import annotations

import argparse
import csv
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

FEATURE_RE = re.compile(r"^ {5}(\S+)\s+")
# CDS names that are not mitochondrial genes but are worth counting separately
PLASTID_LIKE = re.compile(r"^(psa|psb|pet|ndh|rbc|rpo|ycf|clp|ccsa|cema|matk|accd|infa|lhb|chl|ftsh|atp[bcefhi]$|rpl23|rpl22|rpl32|rpl33|rpl36|rpl14|rpl20)", re.I)
ORF_LIKE = re.compile(r"^(orf|ymf|hypothetical|mat-|rnaseh|rna_?pol|rnap|dpo|ltra|dna_?pol)", re.I)
QUAL_RE = re.compile(r'^ {21}/(\w+)(?:=(.*))?$')


def load_aliases(path: Path) -> tuple[dict[str, str], list[str], dict[str, str]]:
    alias, order, cls = {}, [], {}
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            alias[row["alias"].lower()] = row["canonical"]
            if row["canonical"] not in cls:
                order.append(row["canonical"])
                cls[row["canonical"]] = row["class"]
    return alias, order, cls


def normalise(name: str, alias: dict[str, str]) -> str | None:
    n = name.strip().lower().replace(" ", "")
    if n in alias:
        return alias[n]
    # common decorations: nad1-a, nad1_exon, atp1.2, cox1-copy2, orf25(atp4)
    m = re.search(r"\(([^)]+)\)", n)
    if m and m.group(1) in alias:
        return alias[m.group(1)]
    # copy or exon suffixes: rps2A/rps2B, nad4a, rps19b, ccmFc1/ccmFc2 (digit only after a letter,
    # so cox11 is never read as cox1)
    for pat in (r"[-_.](copy)?\d+$", r"[-_.][a-z]+\d*$", r"(exon|ex|part|frag)\d*$",
                r"(?<=\d)[a-e]$", r"(?<=[a-z])[12]$"):
        stripped = re.sub(pat, "", n)
        if stripped in alias:
            return alias[stripped]
    return None


def iter_cds_quals(text: str):
    """Yield the qualifier dict of every CDS feature (gene, product, translation, pseudo ...)."""
    in_feat = False
    key, quals, cur = None, {}, None
    for ln in text.splitlines():
        if ln.startswith("FEATURES"):
            in_feat = True
            continue
        if not in_feat:
            continue
        if ln.startswith(("ORIGIN", "CONTIG", "//")):
            break
        m = FEATURE_RE.match(ln)
        if m:
            if key == "CDS":
                yield quals
            key, quals, cur = m.group(1), {}, None
            continue
        q = QUAL_RE.match(ln)
        if q:
            cur = q.group(1)
            quals[cur] = (q.group(2) or "").strip('"')
        elif cur and ln.startswith(" " * 21):
            quals[cur] = (quals[cur] + " " + ln.strip()).strip('"')
    if key == "CDS":
        yield quals


def iter_gene_names(text: str):
    """Yield (name, is_pseudo) for every 'gene' feature (genes annotated without a CDS,
    and pseudogenes, which are usually a 'gene' feature with /pseudo and no CDS)."""
    in_feat, key, quals = False, None, {}

    def emit():
        if key == "gene" and quals.get("gene"):
            return (quals["gene"], "pseudo" in quals or "pseudogene" in quals)
        return None

    for ln in text.splitlines():
        if ln.startswith("FEATURES"):
            in_feat = True
            continue
        if not in_feat:
            continue
        if ln.startswith(("ORIGIN", "CONTIG", "//")):
            break
        m = FEATURE_RE.match(ln)
        if m:
            e = emit()
            if e:
                yield e
            key, quals = m.group(1), {}
            continue
        q = QUAL_RE.match(ln)
        if q:
            quals[q.group(1)] = (q.group(2) or "").strip('"')
    e = emit()
    if e:
        yield e


def iter_cds(text: str):
    """Yield (gene, product, is_pseudo) for every CDS feature in a GenBank record."""
    in_feat = False
    key, quals, cur = None, {}, None

    def emit():
        if key == "CDS":
            return (quals.get("gene", ""), quals.get("product", ""), "pseudo" in quals or "pseudogene" in quals)
        return None

    for ln in text.splitlines():
        if ln.startswith("FEATURES"):
            in_feat = True
            continue
        if not in_feat:
            continue
        if ln.startswith(("ORIGIN", "CONTIG", "//")):
            break
        m = FEATURE_RE.match(ln)
        if m:
            e = emit()
            if e:
                yield e
            key, quals, cur = m.group(1), {}, None
            continue
        q = QUAL_RE.match(ln)
        if q:
            cur = q.group(1)
            quals[cur] = (q.group(2) or "").strip('"')
        elif cur and ln.startswith(" " * 21):
            quals[cur] = (quals[cur] + " " + ln.strip()).strip('"')
    e = emit()
    if e:
        yield e


PRODUCT_PATTERNS = [
    (re.compile(r"ribosomal protein\s+([SL])(\d+)", re.I), lambda m: f"rp{m.group(1).lower()}{m.group(2)}".replace("rpss", "rps")),
    (re.compile(r"succinate dehydrogenase subunit\s+(\d)", re.I), lambda m: f"sdh{m.group(1)}"),
    (re.compile(r"NADH dehydrogenase subunit\s+(\d+L?)", re.I), lambda m: f"nad{m.group(1)}"),
    (re.compile(r"cytochrome c oxidase subunit\s+(\d|III|II|I)\b", re.I),
     lambda m: "cox" + {"I": "1", "II": "2", "III": "3"}.get(m.group(1).upper(), m.group(1))),
    (re.compile(r"ATP synthase (?:F0 )?subunit\s+(\d+)", re.I), lambda m: f"atp{m.group(1)}"),
    (re.compile(r"(?:apo)?cytochrome b\b", re.I), lambda m: "cob"),
    (re.compile(r"maturase\s*R", re.I), lambda m: "matr"),
]


EXTRA_PRODUCT: list = []


def load_product_map(path) -> None:
    """Extra /product regex -> gene rules (e.g. references/plastid_product_map.tsv); None clears them."""
    EXTRA_PRODUCT.clear()
    if not path:
        return
    with open(path, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            EXTRA_PRODUCT.append((re.compile(row["pattern"], re.I), row["gene"]))


def name_from_product(product: str, alias: dict[str, str]) -> str | None:
    """Fallback when /gene is missing: map common /product wording to a gene name."""
    for pat, gene in EXTRA_PRODUCT:
        if pat.search(product) and gene.lower() in alias:
            return alias[gene.lower()]
    for pat, fn in PRODUCT_PATTERNS:
        m = pat.search(product)
        if m:
            cand = fn(m).lower()
            hit = alias.get(cand)
            if hit:
                return hit
    for tok in re.findall(r"[A-Za-z]+[0-9]*[A-Za-z]?", product):
        hit = alias.get(tok.lower())
        if hit:
            return hit
    return None


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--manifest", required=True, help="manifest.tsv written by fetch_organelle_genomes.py")
    ap.add_argument("--aliases", default=str(Path(__file__).resolve().parent.parent / "references" / "gene_aliases.tsv"))
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--product-map", help="TSV of /product regex -> gene (plastid run)")
    ap.add_argument("--all-genomes", action="store_true", help="Keep every genome, not one per species")
    ap.add_argument("--keep-unannotated", action="store_true", help="Also keep genomes marked unannotated")
    args = ap.parse_args(argv)
    load_product_map(args.product_map)

    manifest = Path(args.manifest)
    base = manifest.parent
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    alias, genes, gene_class = load_aliases(Path(args.aliases))

    with open(manifest, encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))

    # ---- group records into genomes --------------------------------------
    genomes: dict[str, list[dict]] = defaultdict(list)
    for r in rows:
        genomes[r["genome_id"]].append(r)

    def genome_meta(gid: str, parts: list[dict]) -> dict:
        p0 = parts[0]
        return {
            "genome_id": gid,
            "organism": p0["organism"], "taxid": p0["taxid"], "group": p0["group"],
            "order": p0["order"], "family": p0["family"], "source_db": p0["source_db"],
            "n_parts": len(parts),
            "total_length_bp": sum(int(x["length_bp"] or 0) for x in parts),
            "n_distinct_cds_genes_raw": len({g for x in parts for g in x["cds_genes"].split(",") if g}),
            "genome_annotation": p0["genome_annotation"],
            "has_refseq_copy_here": "yes" if any(x["has_refseq_copy_here"] == "yes" for x in parts) else "no",
            "update_date": max(x["update_date"] for x in parts),
            "accessions": ",".join(x["accession"] for x in parts),
        }

    metas = [genome_meta(g, p) for g, p in genomes.items()]
    metas = [m for m in metas if args.keep_unannotated or m["genome_annotation"] == "annotated"]
    metas = [m for m in metas if m["has_refseq_copy_here"] == "no"]  # RefSeq copy is kept instead

    def date_key(d: str) -> tuple:
        months = "JAN FEB MAR APR MAY JUN JUL AUG SEP OCT NOV DEC".split()
        try:
            dd, mm, yy = d.split("-")
            return (int(yy), months.index(mm) + 1, int(dd))
        except ValueError:
            return (0, 0, 0)

    if not args.all_genomes:
        best: dict[str, dict] = {}
        for m in metas:
            key = m["taxid"] or m["organism"]
            # most complete genome first (all chromosomes), then RefSeq, then newest
            rank = (m["n_distinct_cds_genes_raw"], m["total_length_bp"], m["source_db"] == "RefSeq",
                    date_key(m["update_date"]))
            if key not in best or rank > best[key]["_rank"]:
                m["_rank"] = rank
                best[key] = m
        metas = list(best.values())

    metas.sort(key=lambda m: (m["group"], m["order"], m["family"], m["organism"]))

    # ---- read CDS features ------------------------------------------------
    unrec: Counter = Counter()
    unrec_example: dict[str, str] = {}
    matrix, pseudo, gene_only = {}, {}, {}
    for m in metas:
        counts, pcounts, gfeat, gpseudo = Counter(), Counter(), Counter(), Counter()
        m["n_orf_cds"], m["n_plastid_like_cds"] = 0, 0
        for x in genomes[m["genome_id"]]:
            path = base / x["file"]
            if not path.exists():
                sys.exit(f"Missing {path}. Run build_annotation_matrix.py on the manifest.tsv that sits next to "
                         f"the downloaded gb/ folder (the one fetch_organelle_genomes.py wrote).")
            text = path.read_text(encoding="utf-8", errors="replace")
            for gname, g_pseudo in iter_gene_names(text):
                canon_g = normalise(gname, alias)
                if canon_g:
                    if g_pseudo:
                        gpseudo[canon_g] += 1
                    else:
                        gfeat[canon_g] += 1
            for gene, product, is_pseudo in iter_cds(text):
                canon = normalise(gene, alias) if gene else None
                if canon is None and not gene:
                    canon = name_from_product(product, alias)
                if canon is None:
                    label = gene or f"[product] {product}"
                    if PLASTID_LIKE.match(label):
                        m["n_plastid_like_cds"] += 1
                        continue
                    if ORF_LIKE.match(label) or ORF_LIKE.match(product) or "hypothetical" in product.lower():
                        m["n_orf_cds"] += 1
                        continue
                    unrec[label] += 1
                    unrec_example.setdefault(label, x["accession"])
                    continue
                (pcounts if is_pseudo else counts)[canon] += 1
        matrix[m["genome_id"]] = counts
        # pseudogenes: /pseudo CDS, or a /pseudo gene feature with no CDS of that gene
        for g, n in gpseudo.items():
            if counts[g] == 0 and pcounts[g] == 0:
                pcounts[g] += n
        pseudo[m["genome_id"]] = pcounts
        # gene features with no CDS of that gene anywhere in the genome
        gene_only[m["genome_id"]] = Counter({g: n for g, n in gfeat.items() if counts[g] == 0 and pcounts[g] == 0})

    # ---- write -----------------------------------------------------------
    meta_cols = ["genome_id", "organism", "taxid", "group", "order", "family", "source_db",
                 "n_parts", "total_length_bp", "update_date", "accessions"]

    def write_matrix(path: Path, data: dict):
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(meta_cols + genes)
            for m in metas:
                w.writerow([m[c] for c in meta_cols] + [data[m["genome_id"]].get(g, 0) for g in genes])

    write_matrix(out / "annotation_matrix.tsv", matrix)
    write_matrix(out / "annotation_pseudo.tsv", pseudo)
    write_matrix(out / "annotation_gene_only.tsv", gene_only)

    with open(out / "genomes_selected.tsv", "w", newline="", encoding="utf-8") as fh:
        cols = meta_cols + ["n_distinct_cds_genes_raw", "n_orf_cds", "n_plastid_like_cds", "genome_annotation"]
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(metas)

    with open(out / "unrecognized_cds_names.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["name", "count", "example_accession"])
        for name, n in unrec.most_common():
            w.writerow([name, n, unrec_example[name]])

    # ---- short summary ---------------------------------------------------
    print(f"Genomes kept: {len(metas)}", file=sys.stderr)
    by_group = Counter(m["group"] for m in metas)
    print("By group: " + ", ".join(f"{k} {v}" for k, v in by_group.most_common()), file=sys.stderr)
    print(f"Unrecognised CDS names: {len(unrec)} distinct, {sum(unrec.values())} features "
          f"(see unrecognized_cds_names.tsv)", file=sys.stderr)
    absent = Counter(g for m in metas for g in genes if matrix[m['genome_id']].get(g, 0) == 0)
    print("Most often NOT annotated: " + ", ".join(f"{g} {n}" for g, n in absent.most_common(8)), file=sys.stderr)


if __name__ == "__main__":
    main()
