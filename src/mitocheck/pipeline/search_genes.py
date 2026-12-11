#!/usr/bin/env python3
"""
search_genes.py
===============

Step 3: search every selected genome for every reference protein with
miniprot (spliced protein-to-genome alignment), independently of the
submitter's annotation.

For each genome x gene it reports the best-supported locus:
  * cov          fraction of the reference protein covered, as the UNION of
                 all alignments of that protein (so trans-spliced nad1/nad2/nad5,
                 whose exons lie far apart, still reach full coverage)
  * pos          positives / aligned residues (similarity)
  * fs, st       frameshifts and in-frame stop codons in those alignments
  * fs_core, st_core  the same, but only in the central 80% of the protein
  * n_refs_50    how many different reference proteins cover >= 50% of the gene
  * plastid_like_frac  share of the locus that a plastid decoy protein fits at
                 least as well as the mitochondrial reference (plastid DNA in the
                 mitogenome, MTPT); needs decoys in the reference file
  * loci         where the alignments lie (record:start-end:strand)

Needs miniprot on PATH (conda install -c bioconda miniprot), Linux/WSL.

  python scripts/search_genes.py \
      --genomes data/processed/mito_embryophyta_refseq/genomes_selected.tsv \
      --manifest data/raw/mito_embryophyta_refseq/manifest.tsv \
      --refs references/reference_proteins.faa \
      --out data/processed/mito_embryophyta_refseq/search_hits.tsv --threads 4
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

# Sensitive settings: smaller k-mers and fewer seeds so short, divergent
# proteins (atp8, rps11, sdh4 ...) are found; several alignments per protein
# so exons of trans-spliced genes are all reported.
# Frameshifts and stops in the outer 10% of the protein are not counted as damage:
# C-termini vary between species and many plant mito stop codons are made by RNA editing.
END_MARGIN = 0.10

MINIPROT_OPTS = ["-k5", "-l4", "-n2", "-L20", "--outn=10", "--outs=0.2", "--outc=0.05"]


def genome_fasta(parts: list[Path], out: Path) -> int:
    total = 0
    with open(out, "w", encoding="utf-8") as fh:
        for p in parts:
            text = p.read_text(encoding="utf-8", errors="replace")
            name = p.stem
            if p.suffix.lower() in (".fa", ".fasta", ".fna"):  # plain FASTA (used by the benchmark)
                fh.write(text if text.endswith("\n") else text + "\n")
                total += sum(len(ln.strip()) for ln in text.splitlines() if not ln.startswith(">"))
                continue
            if "\nORIGIN" not in text:
                continue
            seq = re.sub(r"[^A-Za-z]", "", text.split("\nORIGIN", 1)[1].split("\n//", 1)[0])
            fh.write(f">{name}\n{seq}\n")
            total += len(seq)
    return total


def union_len(intervals: list[tuple[int, int]]) -> int:
    tot, cur_s, cur_e = 0, None, None
    for s, e in sorted(intervals):
        if cur_e is None or s > cur_e:
            if cur_e is not None:
                tot += cur_e - cur_s
            cur_s, cur_e = s, e
        else:
            cur_e = max(cur_e, e)
    if cur_e is not None:
        tot += cur_e - cur_s
    return tot


STOPS = {"taa", "tag", "tga"}
CG_RE = re.compile(r"(\d+)([MIDFGNUV])")
CS_RE = re.compile(r":(\d+)|\*([a-z]{3})([A-Z*])|\+([A-Za-z]+)|-([A-Za-z]+)|~[a-z]{2}(\d+)[a-z]{2}")


def frameshift_positions(qs: int, cg: str) -> list[int]:
    """Protein positions of frameshifts, from miniprot's cg CIGAR (F/G ops)."""
    q, out = qs, []
    for n, op in CG_RE.findall(cg):
        n = int(n)
        if op in "MD":
            q += n
        elif op in "UV":
            q += 1
        elif op in "FG":
            out.append(q)
    return out


def stop_positions(qs: int, cs: str) -> list[int]:
    """Protein positions where the genome has an in-frame stop codon, from the cs tag."""
    q, out = qs, []
    for m in CS_RE.finditer(cs):
        if m.group(1):
            q += int(m.group(1))
        elif m.group(2):
            if m.group(2) in STOPS:
                out.append(q)
            q += 1
        elif m.group(5):
            d = m.group(5)
            q += len(d) // 3 if d.islower() else len(d)
    return out


def parse_paf(text: str):
    """Group miniprot PAF lines by gene, then by reference protein."""
    by_gene: dict[str, dict[str, list[dict]]] = defaultdict(lambda: defaultdict(list))
    for ln in text.splitlines():
        f = ln.split("\t")
        if len(f) < 12:
            continue
        tags = dict(t.split(":", 2)[0::2] for t in f[12:] if t.count(":") >= 2)
        q = f[0]
        gene = q.split("|", 1)[0]
        qlen, qs = int(f[1]), int(f[2])
        fs_pos = frameshift_positions(qs, tags.get("cg", ""))
        st_pos = stop_positions(qs, tags.get("cs", ""))
        lo, hi = END_MARGIN * qlen, (1 - END_MARGIN) * qlen
        by_gene[gene][q].append({
            "qlen": qlen, "qs": qs, "qe": int(f[3]), "strand": f[4],
            "t": f[5], "ts": int(f[7]), "te": int(f[8]),
            "AS": int(tags.get("AS", 0)), "np": int(tags.get("np", 0)),
            "fs": int(tags.get("fs", 0)), "st": int(tags.get("st", 0)),
            "fs_core": sum(lo <= x <= hi for x in fs_pos), "st_core": sum(lo <= x <= hi for x in st_pos),
        })
    return by_gene


def summarise_gene(refs: dict[str, list[dict]], decoys: dict[str, list[dict]] | None = None) -> dict:
    per_ref = []
    for q, all_hits in refs.items():
        qlen = all_hits[0]["qlen"]
        # keep a non-redundant chain: best-scoring alignments that cover new parts
        # of the protein (exons of trans-spliced genes); drop secondary partial
        # copies elsewhere in the genome, whose frameshifts are not the gene's
        hits, taken = [], []
        for h in sorted(all_hits, key=lambda h: -h["AS"]):
            overlap = sum(max(0, min(h["qe"], e) - max(h["qs"], s)) for s, e in taken)
            if overlap <= 0.2 * (h["qe"] - h["qs"]):
                hits.append(h)
                taken.append((h["qs"], h["qe"]))
        cov = union_len([(h["qs"], h["qe"]) for h in hits]) / qlen if qlen else 0
        aligned = sum(h["qe"] - h["qs"] for h in hits) or 1
        per_ref.append({
            "ref": q, "cov": min(cov, 1.0), "pos": sum(h["np"] for h in hits) / aligned,
            "AS": sum(h["AS"] for h in hits), "fs": sum(h["fs"] for h in hits),
            "st": sum(h["st"] for h in hits), "n_aln": len(hits),
            "fs_core": sum(h["fs_core"] for h in hits), "st_core": sum(h["st_core"] for h in hits),
            "loci": ";".join(f"{h['t']}:{h['ts'] + 1}-{h['te']}:{h['strand']}" for h in sorted(hits, key=lambda h: h["qs"])),
            "_hits": hits,
        })
    # best = highest coverage, then highest score
    best = max(per_ref, key=lambda r: (round(r["cov"], 2), r["AS"]))
    best["n_refs"] = len(per_ref)
    # plastid-derived? For each alignment of the best chain, compare with the best
    # plastid decoy alignment at the same place; if decoys fit better over most of
    # the chain, the locus is plastid DNA inserted in the mitogenome (MTPT)
    best["ptd_frac"] = 0.0
    if decoys:
        dh = [h for hs in decoys.values() for h in hs]
        chain_len, ptd_len = 0, 0
        for h in best["_hits"]:
            span = h["te"] - h["ts"]
            chain_len += h["qe"] - h["qs"]
            rival = max((d["AS"] for d in dh if d["t"] == h["t"]
                         and min(d["te"], h["te"]) - max(d["ts"], h["ts"]) >= 0.5 * span), default=-1)
            if rival >= h["AS"]:
                ptd_len += h["qe"] - h["qs"]
        best["ptd_frac"] = ptd_len / chain_len if chain_len else 0.0
    best["n_refs_50"] = sum(1 for r in per_ref if r["cov"] >= 0.5)
    return best


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--genomes", required=True, help="genomes_selected.tsv from build_annotation_matrix.py")
    ap.add_argument("--manifest", required=True, help="manifest.tsv next to the gb/ folder")
    ap.add_argument("--refs", default="references/reference_proteins.faa")
    ap.add_argument("--out", required=True)
    ap.add_argument("--threads", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--miniprot", default=shutil.which("miniprot") or "miniprot")
    ap.add_argument("--limit", type=int, default=0, help="Only the first N genomes (tests)")
    ap.add_argument("--time-budget", type=float, default=0,
                    help="Stop starting new genomes after this many seconds (0 = no limit); rerun to resume")
    args = ap.parse_args(argv)

    if not shutil.which(args.miniprot) and not Path(args.miniprot).exists():
        sys.exit("miniprot not found. Install it (conda install -c bioconda miniprot) or pass --miniprot PATH.")

    base = Path(args.manifest).parent
    with open(args.manifest, encoding="utf-8") as fh:
        files = {r["accession"]: base / r["file"] for r in csv.DictReader(fh, delimiter="\t")}
    with open(args.genomes, encoding="utf-8") as fh:
        genomes = list(csv.DictReader(fh, delimiter="\t"))
    if args.limit:
        genomes = genomes[: args.limit]

    genes_in_refs = []
    with open(args.refs, encoding="utf-8") as fh:
        for ln in fh:
            if ln.startswith(">"):
                g = ln[1:].split("|", 1)[0]
                if g.startswith("ptd_"):
                    continue  # plastid decoys, not genes to report
                if g not in genes_in_refs:
                    genes_in_refs.append(g)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    done = set()
    if out.exists():  # resume
        with open(out, encoding="utf-8") as fh:
            done = {r["genome_id"] for r in csv.DictReader(fh, delimiter="\t")}
    cols = ["genome_id", "organism", "gene", "found", "cov", "pos", "fs", "st", "fs_core", "st_core", "n_aln",
            "n_refs", "n_refs_50", "plastid_like_frac", "best_ref", "loci"]
    new_file = not out.exists() or out.stat().st_size == 0
    fh_out = open(out, "a", newline="", encoding="utf-8")
    w = csv.writer(fh_out, delimiter="\t")
    if new_file:
        w.writerow(cols)

    t0 = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        for i, g in enumerate(genomes, 1):
            if g["genome_id"] in done:
                continue
            if args.time_budget and time.time() - t0 > args.time_budget:
                print(f"  time budget reached after {i - 1} genomes; rerun the same command to resume", file=sys.stderr)
                break
            parts = [files[a] for a in g["accessions"].split(",") if a in files]
            fa = Path(tmp) / "genome.fa"
            if genome_fasta(parts, fa) == 0:
                print(f"  {g['genome_id']}: no sequence, skipped", file=sys.stderr)
                continue
            res = subprocess.run([args.miniprot, "-t", str(args.threads), *MINIPROT_OPTS, str(fa), args.refs],
                                 capture_output=True, text=True)
            if res.returncode != 0:
                print(f"  {g['genome_id']}: miniprot failed: {res.stderr[-300:]}", file=sys.stderr)
                continue
            by_gene = parse_paf(res.stdout)
            rows_out = []
            for gene in genes_in_refs:
                if gene in by_gene:
                    b = summarise_gene(by_gene[gene], by_gene.get("ptd_" + gene))
                    rows_out.append([g["genome_id"], g["organism"], gene, "yes", f"{b['cov']:.3f}", f"{b['pos']:.3f}",
                                b["fs"], b["st"], b["fs_core"], b["st_core"], b["n_aln"], b["n_refs"], b["n_refs_50"],
                                f"{b['ptd_frac']:.2f}",
                                b["ref"], b["loci"]])
                else:
                    rows_out.append([g["genome_id"], g["organism"], gene, "no", "0", "0", 0, 0, 0, 0, 0, 0, 0, "0", "", ""])
            w.writerows(rows_out)
            fh_out.flush()
            if i % 10 == 0 or i == len(genomes):
                el = time.time() - t0
                print(f"  searched {i}/{len(genomes)} genomes ({el / 60:.1f} min)", file=sys.stderr)
    fh_out.close()
    print(f"Done -> {out}", file=sys.stderr)


if __name__ == "__main__":
    main()
