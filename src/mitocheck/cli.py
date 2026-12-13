"""mitocheck: check the protein-gene content of plant mitochondrial and plastid genomes.

    mitocheck run genome.gb [more.gb ...] -o report_dir
    mitocheck run assembly.fasta --organism "Artemisia herba-alba" --order Asterales --family Asteraceae -o out
    mitocheck run plastome.gb --organelle plastid -o report_dir
"""
from __future__ import annotations

import argparse
import shutil
import tempfile
import sys
import time
from importlib import resources
from pathlib import Path

from . import __version__
from .inputs import stage
from .organelle import PROFILES
from .pipeline import (apply_verification, build_annotation_matrix, classify_genes, search_genes,
                       verify_calls)
from .report import write_outputs

CORE_GENES = PROFILES["mitochondrion"]["core"]
# genes in which one alignment frameshift is noise (learned on the mitochondrial atlas)
ATLAS_FS_TOLERATED = PROFILES["mitochondrion"]["fs_tolerated"]


def data_file(name: str) -> str:
    return str(resources.files("mitocheck.data").joinpath(name))


def find_tool(name: str, given: str | None) -> str | None:
    if given:
        return given if Path(given).exists() or shutil.which(given) else None
    return shutil.which(name)


def log(msg: str) -> None:
    print(f"[mitocheck] {msg}", file=sys.stderr, flush=True)


def cmd_run(args) -> int:
    prof = PROFILES[args.organelle]
    inputs = [Path(p) for p in args.inputs]
    for p in inputs:
        if not p.exists():
            sys.exit(f"Input not found: {p}")
    miniprot = find_tool("miniprot", args.miniprot)
    if not miniprot:
        sys.exit("miniprot not found. Install it (conda install -c bioconda miniprot) or pass --miniprot PATH.")
    tblastn = None if args.no_verify else find_tool("tblastn", args.tblastn)
    args.verify = bool(tblastn)
    if not tblastn and not args.no_verify:
        log("tblastn (BLAST+) not found: skipping the recheck of disputed calls. Without it, genes annotated "
            "under another name are reported as not annotated. Install BLAST+ for the full check.")

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    # a fresh work folder each run, so results never come from an earlier run's files
    work = Path(tempfile.mkdtemp(prefix="work_", dir=out)) if args.keep_work else Path(tempfile.mkdtemp(prefix="mitocheck_"))
    proc = work / "processed"
    t0 = time.time()

    log(f"reading {len(inputs)} input file(s)")
    manifest, rows = stage(inputs, work, organism=args.organism, lineage=args.lineage, group=args.group,
                           order=args.order, family=args.family, circular=not args.linear, organelle=args.organelle)
    n_genomes = len({r["genome_id"] for r in rows})
    log(f"{n_genomes} genome(s), {len(rows)} record(s)")

    bam = ["--manifest", str(manifest), "--aliases", data_file(prof["aliases"]),
           "--outdir", str(proc), "--all-genomes", "--keep-unannotated"]
    if prof["product_map"]:
        bam += ["--product-map", data_file(prof["product_map"])]
    build_annotation_matrix.main(bam)
    log(f"searching {len(prof['order'])} {prof['adjective']} protein-coding genes with miniprot")
    search_genes.main(["--genomes", str(proc / "genomes_selected.tsv"), "--manifest", str(manifest),
                       "--refs", data_file(prof["refs"]), "--out", str(proc / "search_hits.tsv"),
                       "--threads", str(args.threads), "--miniprot", miniprot])
    cl = ["--processed", str(proc), "--core-genes", *prof["core"], "--min-core", str(prof["min_core"]),
          "--min-core-small", str(prof["min_core_small"]), "--small-genome-bp", str(prof["small_genome_bp"])]
    if prof["gene_min_cov"]:
        cl += ["--gene-min-cov", prof["gene_min_cov"]]
    if n_genomes < 20 or args.atlas_fs_rules:
        cl += ["--fs-tolerate", *prof["fs_tolerated"]]
    classify_genes.main(cl)

    if args.verify:
        log("checking disputed calls with tblastn")
        v1, v2 = proc / "verify_disputed.tsv", proc / "verify_core_absent.tsv"
        common = ["--results", str(proc), "--gb-dir", str(work / "gb"), "--manifest", str(manifest),
                  "--refs", data_file(prof["refs"]), "--tblastn", tblastn]
        absent = ["--statuses", "absent"] + (["--genes", *prof["verify_absent_genes"]] if prof["verify_absent_genes"] else [])
        for extra, dest in ((["--statuses", "missed_by_annotation", "unannotated_fragment"], v1), (absent, v2)):
            try:
                verify_calls.main(common + extra + ["--out", str(dest)])
            except SystemExit as e:  # the script exits when no call needs checking
                if e.code not in (None, 0) and "No calls" not in str(e.code):
                    raise
        done = [str(v) for v in (v1, v2) if v.exists()]
        if done:
            apply_verification.main(["--processed", str(proc), "--verify", *done])

    res = write_outputs(proc, out, rows, __version__, work=work, verified=args.verify, organelle=args.organelle)
    if args.keep_work:
        log(f"intermediate files kept in {work}")
    else:
        shutil.rmtree(work, ignore_errors=True)
    log(f"done in {time.time() - t0:.0f} s: {res['genomes']} genome(s), {res['issues_high']} HIGH issue(s)")
    log(f"open {out / 'mitocheck_report.html'}")
    return 0


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="mitocheck", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--version", action="version", version=f"mitocheck {__version__}")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="Check one or more genomes (one file per genome)")
    r.add_argument("inputs", nargs="+", help="GenBank (.gb/.gbk) or FASTA files; one file = one genome")
    r.add_argument("-o", "--outdir", required=True)
    r.add_argument("--organelle", default="mitochondrion", choices=sorted(PROFILES),
                   help="Genome type: mitochondrion (44 genes, default) or plastid (85 genes)")
    r.add_argument("-t", "--threads", type=int, default=2)
    r.add_argument("--no-verify", action="store_true",
                   help="Skip the tblastn recheck of disputed calls (it runs by default when BLAST+ is installed)")
    r.add_argument("--organism", default="", help="Organism name (FASTA input, or to override GenBank)")
    r.add_argument("--lineage", default="", help='NCBI-style lineage, e.g. "Eukaryota; Viridiplantae; ...; Asterales; Asteraceae"')
    r.add_argument("--group", default="", choices=["", "angiosperm", "gymnosperm", "fern_lycophyte", "bryophyte"])
    r.add_argument("--order", default="", help="Order, e.g. Lamiales (used to compare with relatives)")
    r.add_argument("--family", default="", help="Family, e.g. Lamiaceae (used to compare with relatives)")
    r.add_argument("--linear", action="store_true", help="FASTA sequences are linear (default: circular)")
    r.add_argument("--atlas-fs-rules", action="store_true",
                   help="Use the atlas list of frameshift-tolerant genes even for 20 or more genomes")
    r.add_argument("--miniprot", help="Path to miniprot")
    r.add_argument("--tblastn", help="Path to tblastn")
    r.add_argument("--keep-work", action="store_true", help="Keep intermediate files in OUTDIR/work_*")
    r.set_defaults(func=cmd_run)
    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
