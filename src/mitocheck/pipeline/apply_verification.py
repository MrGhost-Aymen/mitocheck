#!/usr/bin/env python3
"""
apply_verification.py
=====================

Feed the tblastn verification (verify_calls.py) back into the gene statuses,
so step 5 counts losses on checked calls.

Changes (original status -> verified status):
  missed_by_annotation + confirmed_missed       -> missed_by_annotation (unchanged)
  missed_by_annotation + annotated_other_name   -> mislabelled  (present, annotated under a wrong name)
  missed_by_annotation + confirmed_partial      -> unannotated_fragment
  missed_by_annotation + different_locus/not_confirmed -> unverified (treated as not present)
  absent / unannotated_fragment + hit_found or fuller_copy_found,
        coverage >= 0.7 and no stop codons      -> found_by_tblastn (present; miniprot missed it)
  absent + hit_found with lower coverage        -> unannotated_fragment
  unannotated_fragment + confirmed_pseudogene   -> unannotated_pseudogene
  unannotated_fragment + not_confirmed          -> absent

Writes gene_status.tsv and status_matrix.tsv in place (the unverified versions
are kept as *_unverified.tsv) plus verification_changes.tsv.

  python scripts/apply_verification.py --processed data/processed/mito_embryophyta_all \\
      --verify data/processed/mito_embryophyta_all/verify_missed.tsv \\
               data/processed/mito_embryophyta_all/verify_core_absent.tsv
"""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
from collections import Counter
from pathlib import Path


def decide(status: str, v: dict) -> str:
    verdict = v["verdict"]
    cov = float(v.get("tblastn_cov") or 0)
    stops = int(v.get("stops_in_hit") or 0)
    if status == "missed_by_annotation":
        return {"confirmed_missed": status, "annotated_other_name": "mislabelled",
                "confirmed_partial": "unannotated_fragment"}.get(verdict, "unverified")
    if status in ("absent", "unannotated_fragment"):
        if verdict in ("hit_found", "fuller_copy_found"):
            return "found_by_tblastn" if cov >= 0.7 and stops == 0 else "unannotated_fragment"
        if status == "unannotated_fragment" and verdict == "confirmed_pseudogene":
            return "unannotated_pseudogene"
        if status == "unannotated_fragment" and verdict == "not_confirmed":
            return "absent"
    return status


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--processed", required=True)
    ap.add_argument("--verify", nargs="+", required=True, help="verify_calls.py output files")
    args = ap.parse_args(argv)
    proc = Path(args.processed)

    ver = {}
    for f in args.verify:
        with open(f, encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                ver[(r["genome_id"], r["gene"])] = r

    gs, sm = proc / "gene_status.tsv", proc / "status_matrix.tsv"
    for f in (gs, sm):
        backup = f.with_name(f.stem + "_unverified.tsv")
        if not backup.exists():  # keep the first, unverified version
            shutil.copy(f, backup)
    with open(proc / "gene_status_unverified.tsv", encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    changes, new_status = [], {}
    for r in rows:
        v = ver.get((r["genome_id"], r["gene"]))
        if v:
            new = decide(r["status"], v)
            if new != r["status"]:
                changes.append([r["genome_id"], r["organism"], r["gene"], r["status"], new, v["verdict"],
                                v.get("tblastn_cov", ""), v.get("stops_in_hit", "")])
                r["status"] = new
        new_status[(r["genome_id"], r["gene"])] = r["status"]
    with open(gs, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    with open(proc / "status_matrix_unverified.tsv", encoding="utf-8") as fh:
        mrows = list(csv.DictReader(fh, delimiter="\t"))
    for m in mrows:
        for k in m:
            if (m["genome_id"], k) in new_status:
                m[k] = new_status[(m["genome_id"], k)]
    with open(sm, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(mrows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(mrows)

    with open(proc / "verification_changes.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["genome_id", "organism", "gene", "status_before", "status_after", "tblastn_verdict",
                    "tblastn_cov", "stops_in_hit"])
        w.writerows(changes)
    c = Counter((x[3], x[4]) for x in changes)
    print(f"{len(changes)} statuses changed by verification:", file=sys.stderr)
    for (a, b), n in c.most_common():
        print(f"  {a:24s} -> {b:24s} {n}", file=sys.stderr)


if __name__ == "__main__":
    main()
