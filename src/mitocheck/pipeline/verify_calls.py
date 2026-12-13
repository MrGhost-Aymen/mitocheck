#!/usr/bin/env python3
"""
verify_calls.py
===============

Independent check of the classifier's calls with tblastn (BLAST+), a
different aligner from the miniprot search.

For each call it:
  1. searches the genome (all its chromosomes) with up to 3 reference proteins
     of that gene from different lineages (tblastn, standard genetic code)
  2. measures protein coverage (non-overlapping HSPs), identity, e-value and
     stop codons inside the hit
  3. checks the hit lies where miniprot put it (same record, overlapping)
  4. lists every feature the GenBank record has at that spot: none = a true
     annotation omission; a feature under another name (orf..., a typo) = a
     mislabel, not an omission

Verdicts
  missed_by_annotation calls:
    confirmed_missed        strong hit (coverage >= 0.7, e <= 1e-10), same locus, no feature there
    annotated_other_name    strong hit, but the record has a CDS/gene there under another name
    confirmed_partial       hit at the locus but coverage < 0.7
    different_locus         strong hit elsewhere than miniprot's locus
    not_confirmed           no convincing tblastn hit
  annotated_disrupted calls:
    confirmed_disrupted     full-length hit with stop codons
    no_stop_found           full-length hit without stops: frameshift only, or a search artefact
  annotated_unsupported calls:
    copy_found / weak_copy_found / still_unsupported
  absent calls:
    confirmed_absent        no hit with e <= 1e-5 and coverage >= 0.3
    hit_found               tblastn finds something: look at it
  pseudogene calls:
    confirmed_pseudogene    full-length hit with in-frame stop codons
    intact_copy_found       full-length hit without stops: look at it
    confirmed_partial / not_confirmed
  fragment calls:
    confirmed_fragment      partial hit only
    fuller_copy_found       tblastn finds a full-length copy without stops: look at it
    confirmed_pseudogene    full-length copy with stops
    not_confirmed           nothing found: the gene is really absent

Needs tblastn on PATH (BLAST+; on Windows use the BLAST+ installer, or WSL).

  python scripts/verify_calls.py --results results/refseq_full \\
      --gb-dir data/raw/mito_embryophyta_refseq/gb --sample 30
"""

from __future__ import annotations

import argparse
import csv
import random
import re
import shutil
import subprocess
import sys
import tempfile
from collections import defaultdict
from pathlib import Path

FEATURE_RE = re.compile(r"^ {5}(\S+)\s+(.*)$")
QUAL_RE = re.compile(r'^ {21}/(\w+)(?:=(.*))?$')


def read_fasta(path: Path) -> dict[str, str]:
    seqs, name = {}, None
    for ln in path.read_text(encoding="utf-8").splitlines():
        if ln.startswith(">"):
            name = ln[1:].strip()
            seqs[name] = []
        elif name:
            seqs[name].append(ln.strip())
    return {k: "".join(v) for k, v in seqs.items()}


def gb_sequence_and_features(path: Path):
    """Return (sequence, [(key, start, end, label)]) for one GenBank record."""
    text = path.read_text(encoding="utf-8", errors="replace")
    seq = re.sub(r"[^A-Za-z]", "", text.split("\nORIGIN", 1)[1].split("\n//", 1)[0]) if "\nORIGIN" in text else ""
    feats = []
    in_feat, key, loc, quals, cur = False, None, "", {}, None

    def flush():
        if key and key not in ("source",):
            spans = [(int(a), int(b)) for a, b in re.findall(r"<?(\d+)\.\.>?(\d+)", loc)]
            if spans:
                label = quals.get("gene") or quals.get("product") or quals.get("note", "")[:40]
                feats.append((key, min(s for s, _ in spans), max(e for _, e in spans), label, spans))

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
            flush()
            key, loc, quals, cur = m.group(1), m.group(2).strip(), {}, None
            continue
        q = QUAL_RE.match(ln)
        if q:
            cur = q.group(1)
            quals[cur] = (q.group(2) or "").strip('"')
        elif ln.startswith(" " * 21):
            if cur:
                quals[cur] = (quals[cur] + " " + ln.strip()).strip('"')
            else:
                loc += ln.strip()  # location continues on the next line
    flush()
    return seq, feats


def parse_loci(loci: str) -> list[tuple[str, int, int]]:
    out = []
    for part in filter(None, loci.split(";")):
        m = re.match(r"(.+):(\d+)-(\d+):[+-]", part)
        if m:
            out.append((m.group(1), int(m.group(2)), int(m.group(3))))
    return out


def union_len(iv: list[tuple[int, int]]) -> int:
    tot, cs, ce = 0, None, None
    for s, e in sorted(iv):
        if ce is None or s > ce:
            if ce is not None:
                tot += ce - cs + 1
            cs, ce = s, e
        else:
            ce = max(ce, e)
    return tot + (ce - cs + 1 if ce is not None else 0)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--results", required=True, help="Folder with gene_status.tsv and manifest.tsv")
    ap.add_argument("--gb-dir", required=True, help="Folder with the downloaded .gb files")
    ap.add_argument("--refs", default="references/reference_proteins.faa")
    ap.add_argument("--manifest", help="manifest.tsv (default: <results>/manifest.tsv, else <gb-dir>/../manifest.tsv)")
    ap.add_argument("--statuses", nargs="+", default=["missed_by_annotation"],
                    help="Which calls to verify, e.g. missed_by_annotation absent")
    ap.add_argument("--genes", nargs="*", help="Only these genes")
    ap.add_argument("--organisms", nargs="*", help="Only organisms whose name contains one of these")
    ap.add_argument("--sample", type=int, default=0, help="Random sample of N calls (0 = all)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--tblastn", default=shutil.which("tblastn") or "tblastn")
    ap.add_argument("--out", help="Default: <results>/verify_report.tsv")
    args = ap.parse_args(argv)

    if not (shutil.which(args.tblastn) or Path(args.tblastn).exists()):
        sys.exit("tblastn not found: install BLAST+ or pass --tblastn PATH")

    res = Path(args.results)
    gbdir = Path(args.gb_dir)
    with open(res / "gene_status.tsv", encoding="utf-8") as fh:
        calls = [r for r in csv.DictReader(fh, delimiter="\t") if r["status"] in args.statuses]
    if args.genes:
        calls = [c for c in calls if c["gene"] in args.genes]
    if args.organisms:
        calls = [c for c in calls if any(o.lower() in c["organism"].lower() for o in args.organisms)]
    if args.sample and len(calls) > args.sample:
        random.seed(args.seed)
        calls = random.sample(calls, args.sample)
    if not calls:
        sys.exit("No calls match.")

    man = Path(args.manifest) if args.manifest else res / "manifest.tsv"
    if not man.exists():
        man = gbdir.parent / "manifest.tsv"
    with open(man, encoding="utf-8") as fh:
        parts = defaultdict(list)
        for r in csv.DictReader(fh, delimiter="\t"):
            parts[r["genome_id"]].append(r["accession"])

    refs = read_fasta(Path(args.refs))
    by_gene = defaultdict(list)
    for name, seq in refs.items():
        if not name.startswith("ptd_"):
            by_gene[name.split("|", 1)[0]].append((name, seq))

    out_path = Path(args.out) if args.out else res / "verify_report.tsv"
    cols = ["genome_id", "organism", "gene", "call", "verdict", "tblastn_cov", "tblastn_ident", "evalue",
            "stops_in_hit", "hit_locus", "miniprot_locus", "features_at_hit", "overlapping_neighbours", "queries"]
    rows = []
    cache: dict[str, tuple] = {}
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        for i, c in enumerate(calls, 1):
            gid = c["genome_id"]
            if gid not in cache:
                seqs, feats = {}, {}
                for acc in parts.get(gid, []):
                    p = gbdir / f"{acc}.gb"
                    if p.exists():
                        s, f = gb_sequence_and_features(p)
                        seqs[acc], feats[acc] = s, f
                fa = tmp / f"{gid}.fa"
                fa.write_text("".join(f">{a}\n{s}\n" for a, s in seqs.items()), encoding="utf-8")
                cache = {gid: (fa, feats, bool(seqs))}  # keep one genome in memory at a time
            fa, feats, ok = cache[gid]
            if not ok:
                rows.append([gid, c["organism"], c["gene"], c["status"], "gb_file_missing"] + [""] * 9)
                continue

            # up to 3 queries: miniprot's best reference + two from other lineages
            cand = by_gene.get(c["gene"], [])
            best = [x for x in cand if x[0] == c.get("best_ref")]
            others, seen_groups = [], {best[0][0].split("|")[2]} if best else set()
            for x in cand:
                grp = x[0].split("|")[2]
                if x not in best and grp not in seen_groups:
                    others.append(x)
                    seen_groups.add(grp)
            queries = (best + others)[:3] or cand[:3]
            qf = tmp / "q.faa"
            qf.write_text("".join(f">{n.split('|')[0]}|{n.split('|')[1]}\n{s}\n" for n, s in queries), encoding="utf-8")

            r = subprocess.run([args.tblastn, "-query", str(qf), "-subject", str(fa), "-evalue", "1e-5",
                                "-seg", "no", "-outfmt",
                                "6 qseqid sseqid qstart qend qlen sstart send evalue pident sseq"],
                               capture_output=True, text=True)
            hsps = defaultdict(list)
            for ln in r.stdout.splitlines():
                f = ln.split("\t")
                if len(f) < 10:
                    continue
                hsps[f[0]].append({"s": f[1], "qs": int(f[2]), "qe": int(f[3]), "qlen": int(f[4]),
                                   "ss": min(int(f[5]), int(f[6])), "se": max(int(f[5]), int(f[6])),
                                   "e": float(f[7]), "id": float(f[8]), "sseq": f[9]})
            best_q = None
            for q, hs in hsps.items():
                # keep a non-redundant set of HSPs along the protein (exons, trans-spliced parts)
                hs.sort(key=lambda h: h["e"])
                kept, taken = [], []
                for h in hs:
                    ov = sum(max(0, min(h["qe"], e) - max(h["qs"], s)) for s, e in taken)
                    if ov <= 0.2 * (h["qe"] - h["qs"] + 1):
                        kept.append(h)
                        taken.append((h["qs"], h["qe"]))
                cov = union_len(taken) / kept[0]["qlen"]
                score = (round(cov, 2), -min(h["e"] for h in kept))
                if best_q is None or score > best_q[0]:
                    best_q = (score, q, kept, cov)

            mloci = parse_loci(c.get("loci", ""))
            if best_q is None:
                verdict = "confirmed_absent" if c["status"] == "absent" else "not_confirmed"
                rows.append([gid, c["organism"], c["gene"], c["status"], verdict, "0", "", "", "", "",
                             c.get("loci", ""), "", "", ";".join(n.split("|")[1] for n, _ in queries)])
                continue

            _, q, kept, cov = best_q
            emin = min(h["e"] for h in kept)
            ident = sum(h["id"] * (h["qe"] - h["qs"] + 1) for h in kept) / sum(h["qe"] - h["qs"] + 1 for h in kept)
            stops = sum(h["sseq"].count("*") for h in kept)
            hit_loci = [(h["s"], h["ss"], h["se"]) for h in kept]
            same_locus = any(hs == ms and min(he, me) >= max(hb, mb)
                             for hs, hb, he in hit_loci for ms, mb, me in mloci)
            # a feature is "at the hit" only if it covers the same stretch (>= 50% of the
            # hit and >= 50% of the feature): neighbours that just overlap, as sdh4 does
            # with cox3 or rps14 with rpl5, do not count
            at_hit, touching = set(), set()
            for hs, hb, he in hit_loci:
                for key, fs, fe, label, spans in feats.get(hs, []):
                    if key not in ("CDS", "gene"):
                        continue
                    ov = sum(max(0, min(he, b) - max(hb, a) + 1) for a, b in spans)
                    flen = sum(b - a + 1 for a, b in spans)
                    if ov <= 0:
                        continue
                    if ov >= 0.5 * (he - hb + 1) and ov >= 0.5 * flen:
                        at_hit.add(f"{key}:{label}")
                    else:
                        touching.add(f"{key}:{label}")
            strong = cov >= 0.7 and emin <= 1e-10
            if c["status"] in ("unannotated_pseudogene", "annotated_pseudogene"):
                if strong and stops > 0:
                    verdict = "confirmed_pseudogene"
                elif strong:
                    verdict = "intact_copy_found"  # no stops: look at it, may be a real gene
                elif cov >= 0.3 and emin <= 1e-5:
                    verdict = "confirmed_partial"
                else:
                    verdict = "not_confirmed"
            elif c["status"] == "unannotated_fragment":
                if strong and stops == 0:
                    verdict = "fuller_copy_found"  # tblastn sees more than miniprot: look at it
                elif strong:
                    verdict = "confirmed_pseudogene"
                elif cov >= 0.3 and emin <= 1e-5:
                    verdict = "confirmed_fragment"
                else:
                    verdict = "not_confirmed"
            elif c["status"] == "absent":
                verdict = "hit_found" if (cov >= 0.3 and emin <= 1e-5) else "confirmed_absent"
            elif c["status"] == "annotated_disrupted":
                # annotated copy with frameshifts or stops in the miniprot alignment
                if strong and stops > 0:
                    verdict = "confirmed_disrupted"
                elif strong:
                    verdict = "no_stop_found"  # tblastn sees an open copy: frameshift only, or a search artefact
                else:
                    verdict = "not_confirmed"
            elif c["status"] == "annotated_unsupported":
                # annotated, but miniprot found no convincing copy
                if strong:
                    verdict = "copy_found"
                elif cov >= 0.3 and emin <= 1e-5:
                    verdict = "weak_copy_found"
                else:
                    verdict = "still_unsupported"  # divergent or tiny gene, or a wrong annotation: treat as uncertain
            elif strong and not same_locus and mloci:
                verdict = "different_locus"
            elif strong and at_hit:
                verdict = "annotated_other_name"
            elif strong:
                verdict = "confirmed_missed"
            elif same_locus or (cov >= 0.3 and emin <= 1e-5):
                verdict = "confirmed_partial"
            else:
                verdict = "not_confirmed"
            rows.append([gid, c["organism"], c["gene"], c["status"], verdict, f"{cov:.2f}", f"{ident:.1f}",
                         f"{emin:.1e}", stops,
                         ";".join(f"{s}:{b}-{e}" for s, b, e in hit_loci), c.get("loci", ""),
                         "; ".join(sorted(at_hit)), "; ".join(sorted(touching)),
                         ";".join(n.split("|")[1] for n, _ in queries)])
            if i % 10 == 0:
                print(f"  verified {i}/{len(calls)}", file=sys.stderr)

    with open(out_path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(cols)
        w.writerows(rows)
    from collections import Counter
    cnt = Counter(r[4] for r in rows)
    print(f"Verified {len(rows)} calls -> {out_path}", file=sys.stderr)
    for k, v in cnt.most_common():
        print(f"  {k:22s} {v}", file=sys.stderr)


if __name__ == "__main__":
    main()
