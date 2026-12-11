#!/usr/bin/env python3
"""
fetch_organelle_genomes.py
==========================

Download organelle genomes (GenBank flat files with annotation) from NCBI
nuccore, filtered by taxonomy, organelle, RefSeq vs GenBank, completeness
and annotation content, and write a manifest table describing every record.

Standard library only (no Biopython needed), so it runs on Windows, macOS
and Linux with any Python >= 3.9.

Typical use
-----------
  # 1. See how many records a query matches (no download)
  python scripts/fetch_organelle_genomes.py --taxon Embryophyta \
      --organelle mitochondrion --source both --dry-run --email you@example.org

  # 2. Download every complete land-plant mitogenome (GenBank + RefSeq)
  python scripts/fetch_organelle_genomes.py --taxon Embryophyta \
      --organelle mitochondrion --source both \
      --outdir data/raw/mito_embryophyta --email you@example.org --api-key KEY

  # 3. RefSeq only, one family, plastomes
  python scripts/fetch_organelle_genomes.py --taxon Asteraceae \
      --organelle plastid --source refseq --outdir data/raw/plastid_asteraceae

Re-running the same command resumes: records already on disk are skipped and
the manifest is rebuilt from everything in the output folder.

Outputs (inside --outdir)
-------------------------
  gb/<ACCESSION.VERSION>.gb        every record (GenBank flat file with features)
  manifest.tsv                     one row per record, with genome_id grouping the
                                   chromosomes of multi-chromosome genomes and
                                   genome_annotation = annotated / unannotated
                                   (a genome is unannotated when all its records
                                   together carry fewer than --min-features
                                   gene/CDS/tRNA/rRNA features; small gene-free
                                   chromosomes do not count against a genome)
  query.json                       the exact query, date and hit count
"""

from __future__ import annotations

import argparse
import csv
import datetime as _dt
import json
import os
import re
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
TOOL_NAME = "mito_gene_loss_atlas"

# --------------------------------------------------------------------------
# NCBI E-utilities helpers
# --------------------------------------------------------------------------


class Entrez:
    """Minimal, polite E-utilities client with retries and rate limiting."""

    def __init__(self, email: str | None, api_key: str | None):
        self.email = email
        self.api_key = api_key
        # NCBI: 3 requests/s without key, 10/s with key
        self.min_interval = 0.11 if api_key else 0.35
        self._last = 0.0

    def _params(self, extra: dict) -> dict:
        p = {"tool": TOOL_NAME}
        if self.email:
            p["email"] = self.email
        if self.api_key:
            p["api_key"] = self.api_key
        p.update(extra)
        return p

    def request(self, endpoint: str, params: dict, retries: int = 6) -> bytes:
        query = urllib.parse.urlencode(self._params(params))
        # GET for normal requests; POST only when the URL would be too long
        if len(query) < 1000:
            url, data = EUTILS + endpoint + "?" + query, None
        else:
            url, data = EUTILS + endpoint, query.encode()
        delay = 2.0
        for attempt in range(1, retries + 1):
            wait = self.min_interval - (time.time() - self._last)
            if wait > 0:
                time.sleep(wait)
            self._last = time.time()
            try:
                with urllib.request.urlopen(url, data=data, timeout=120) as r:
                    return r.read()
            except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError, ConnectionError) as e:
                code = getattr(e, "code", None)
                if attempt == retries or code in (400, 403, 404):
                    raise
                log(f"  NCBI request failed ({e}); retry {attempt}/{retries - 1} in {delay:.0f}s")
                time.sleep(delay)
                delay = min(delay * 2, 60)
        raise RuntimeError("unreachable")

    def count(self, term: str) -> int:
        raw = self.request("esearch.fcgi", {"db": "nuccore", "term": term, "rettype": "count", "retmode": "json"})
        res = json.loads(raw)["esearchresult"]
        if "ERROR" in res:
            raise SystemExit(f"NCBI rejected the query: {res['ERROR']}")
        return int(res["count"])

    def esearch_uids(self, term: str, total: int, page: int = 5000) -> list[str]:
        """All UIDs matching the query, paged with retstart/retmax."""
        uids: list[str] = []
        for start in range(0, total, page):
            raw = self.request(
                "esearch.fcgi",
                {"db": "nuccore", "term": term, "retstart": start, "retmax": min(page, total - start), "retmode": "json"},
            )
            uids.extend(json.loads(raw)["esearchresult"].get("idlist", []))
            log(f"  ids: {len(uids)}/{total}")
        return uids[:total]

    def esummary(self, uids: list[str], batch: int = 50):
        """Yield summary dicts (accession, title, length...) for a list of UIDs."""
        for i in range(0, len(uids), batch):
            raw = self.request("esummary.fcgi", {"db": "nuccore", "id": ",".join(uids[i:i + batch]), "retmode": "json"})
            res = json.loads(raw).get("result", {})
            for uid in res.get("uids", []):
                yield res[uid]
            log(f"  summaries: {min(i + batch, len(uids))}/{len(uids)}")

    def efetch_gb(self, accessions: list[str]) -> str:
        raw = self.request(
            "efetch.fcgi",
            {"db": "nuccore", "id": ",".join(accessions), "rettype": "gbwithparts", "retmode": "text"},
        )
        return raw.decode("utf-8", errors="replace")


# --------------------------------------------------------------------------
# Query building
# --------------------------------------------------------------------------

ORGANELLE_FILTERS = {
    "mitochondrion": "mitochondrion[filter]",
    "plastid": "(chloroplast[filter] OR plastid[filter])",
    "any": "(mitochondrion[filter] OR chloroplast[filter] OR plastid[filter])",
}


def taxon_clause(taxon: str) -> str:
    taxon = taxon.strip()
    if taxon.lower().startswith("txid"):
        taxon = taxon[4:]
    if taxon.isdigit():
        return f"txid{taxon}[Organism:exp]"
    return f'"{taxon}"[Organism]'


def build_query(args) -> str:
    parts = []
    taxa = [taxon_clause(t) for t in args.taxon]
    parts.append("(" + " OR ".join(taxa) + ")" if len(taxa) > 1 else taxa[0])
    parts.append(ORGANELLE_FILTERS[args.organelle])
    if args.complete_only:
        parts.append('("complete genome"[Title] OR "complete sequence"[Title])')
    if args.source == "refseq":
        parts.append("refseq[filter]")
    if args.min_length:
        parts.append(f"{args.min_length}:999999999[SLEN]")
    if args.mindate or args.maxdate:
        lo = args.mindate or "1900/01/01"
        hi = args.maxdate or "3000/12/31"
        parts.append(f'("{lo}"[PDAT] : "{hi}"[PDAT])')
    if args.extra_term:
        parts.append(f"({args.extra_term})")
    q = " AND ".join(parts)
    for ex in args.exclude_taxon or []:
        q += f" NOT {taxon_clause(ex)}"
    if args.source == "genbank":
        q += " NOT refseq[filter]"
    return q


# --------------------------------------------------------------------------
# GenBank flat-file parsing (stdlib)
# --------------------------------------------------------------------------

FEATURE_RE = re.compile(r"^ {5}(\S+)\s+")
QUAL_RE = re.compile(r'^ {21}/(\w+)(?:=(.*))?$')
OLD_FAMILY_NAMES = {"Compositae", "Gramineae", "Leguminosae", "Palmae", "Umbelliferae",
                    "Cruciferae", "Guttiferae", "Labiatae"}


def split_records(text: str) -> list[str]:
    recs = []
    for chunk in text.split("\n//"):
        chunk = chunk.strip("\n")
        if chunk.startswith("LOCUS"):
            recs.append(chunk + "\n//\n")
    return recs


def _top_blocks(lines: list[str]) -> dict[str, list[str]]:
    """Group header lines by their top-level keyword (LOCUS, DEFINITION, ...)."""
    blocks: dict[str, list[str]] = {}
    key = None
    for ln in lines:
        if ln.startswith("FEATURES") or ln.startswith("ORIGIN") or ln.startswith("CONTIG"):
            break
        if ln[:1] != " " and ln.strip():
            key = ln.split()[0]
            blocks.setdefault(key, []).append(ln[12:].rstrip())
        elif key:
            blocks[key].append(ln.rstrip())
    return blocks


def lineage_groups(lineage: list[str]) -> dict[str, str]:
    lin = set(lineage)
    if "Magnoliopsida" in lin:
        group = "angiosperm"
    elif "Acrogymnospermae" in lin or "Spermatophyta" in lin:
        group = "gymnosperm"
    elif {"Polypodiopsida", "Lycopodiopsida"} & lin:
        group = "fern_lycophyte"
    elif {"Bryophyta", "Marchantiophyta", "Anthocerotophyta"} & lin:
        group = "bryophyte"
    elif "Chlorophyta" in lin or "Streptophyta" in lin:
        group = "green_alga"
    else:
        group = "other"
    family = next((t for t in reversed(lineage) if t.endswith("aceae") or t in OLD_FAMILY_NAMES), "")
    order = next((t for t in reversed(lineage) if t.endswith("ales")), "")
    return {"group": group, "family": family, "order": order}


def parse_record(rec: str) -> dict:
    lines = rec.splitlines()
    locus = lines[0].split()
    blocks = _top_blocks(lines)

    def joined(key: str) -> str:
        return " ".join(x.strip() for x in blocks.get(key, [])).strip()

    accession_version = joined("VERSION").split()[0] if joined("VERSION") else locus[1]
    keywords = joined("KEYWORDS")
    comment = joined("COMMENT")
    definition = joined("DEFINITION").rstrip(".")

    # ORGANISM: first line = name, following lines = lineage
    organism, lineage = "", []
    src = blocks.get("SOURCE", [])
    for i, ln in enumerate(src):
        if ln.strip().startswith("ORGANISM"):
            organism = ln.strip()[len("ORGANISM"):].strip()
            lineage_txt = " ".join(x.strip() for x in src[i + 1:])
            lineage = [t.strip().rstrip(".") for t in lineage_txt.split(";") if t.strip()]
            break

    # LOCUS fields
    length = next((int(locus[i - 1]) for i, t in enumerate(locus) if t in ("bp", "aa") and i > 0), 0)
    topology = "circular" if "circular" in locus else ("linear" if "linear" in locus else "")
    update_date = locus[-1] if re.match(r"\d{2}-[A-Z]{3}-\d{4}", locus[-1]) else ""

    # FEATURES
    counts = {"gene": 0, "CDS": 0, "tRNA": 0, "rRNA": 0, "pseudo": 0}
    cds_genes: set[str] = set()
    trna_products: set[str] = set()
    organelle, taxid, chrom = "", "", ""
    in_feat = False
    cur_key = None
    cur_qual = None
    cur_quals: dict[str, str] = {}

    def flush():
        if cur_key is None:
            return
        if cur_key in counts:
            counts[cur_key] += 1
        if "pseudo" in cur_quals or "pseudogene" in cur_quals:
            counts["pseudo"] += 1
        if cur_key == "CDS" and cur_quals.get("gene"):
            cds_genes.add(cur_quals["gene"])
        if cur_key == "tRNA" and cur_quals.get("product"):
            trna_products.add(cur_quals["product"])

    for ln in lines:
        if ln.startswith("FEATURES"):
            in_feat = True
            continue
        if not in_feat:
            continue
        if ln.startswith("ORIGIN") or ln.startswith("CONTIG") or ln.startswith("//"):
            break
        m = FEATURE_RE.match(ln)
        if m:
            flush()
            cur_key, cur_qual, cur_quals = m.group(1), None, {}
            continue
        q = QUAL_RE.match(ln)
        if q:
            cur_qual = q.group(1)
            val = (q.group(2) or "").strip('"')
            cur_quals[cur_qual] = val
            if cur_key == "source":
                if cur_qual == "organelle" and not organelle:
                    organelle = val
                elif cur_qual == "db_xref" and val.startswith("taxon:") and not taxid:
                    taxid = val.split(":", 1)[1]
                elif cur_qual in ("chromosome", "segment", "plasmid") and not chrom:
                    chrom = val
        elif cur_qual and ln.startswith(" " * 21):
            # continuation of a multi-line qualifier value
            cur_quals[cur_qual] = (cur_quals[cur_qual] + " " + ln.strip()).strip('"')
    flush()

    if not chrom:
        m = re.search(r"chromosome\s+([\w.-]+)", definition, flags=re.I)
        chrom = m.group(1) if m else ""

    is_refseq = "RefSeq" in keywords or bool(re.match(r"^[A-Z]{2}_", accession_version))
    m = re.search(r"(?:identical to|derived from)\s+([A-Z]{1,2}\d{5,8}(?:\.\d+)?)", comment)
    identical_to = m.group(1) if m else ""
    has_sequence = "\nORIGIN" in rec and bool(re.search(r"\n\s+1 [acgtnACGTN]", rec))

    return {
        "accession": accession_version,
        "source_db": "RefSeq" if is_refseq else "GenBank",
        "refseq_identical_to": identical_to,
        "organism": organism,
        "taxid": taxid,
        **lineage_groups(lineage),
        "organelle": organelle,
        "chromosome": chrom,
        "length_bp": length,
        "topology": topology,
        "n_gene": counts["gene"],
        "n_CDS": counts["CDS"],
        "n_tRNA": counts["tRNA"],
        "n_rRNA": counts["rRNA"],
        "n_pseudo": counts["pseudo"],
        "n_distinct_cds_genes": len(cds_genes),
        "cds_genes": ",".join(sorted(cds_genes, key=str.lower)),
        "has_sequence": "yes" if has_sequence else "no",
        "update_date": update_date,
        "definition": definition,
        "lineage": "; ".join(lineage),
    }


# --------------------------------------------------------------------------
# Main workflow
# --------------------------------------------------------------------------


PART_WORD = re.compile(r"\b(chromosome|segment|molecule|circle|contig|scaffold|subgenome|minicircle)\b", re.I)


def _title_key(title: str) -> str:
    """Title with the part label removed: 'X isolate A mitochondrion chromosome 3, complete
    sequence' -> 'x isolate a mitochondrion' (same for every part of one genome)."""
    t = re.sub(r"\b(chromosome|segment|molecule|circle|contig|scaffold|subgenome|minicircle)\b\s*[\w.-]*",
               "", title, flags=re.I)
    t = re.sub(r",?\s*complete (sequence|genome)\.?", "", t, flags=re.I)
    return re.sub(r"\s+", " ", t).strip().lower()


def pick_one_per_species(summaries: list[dict]) -> list[dict]:
    """Before downloading: keep, for each taxid, the most complete submission.

    Records of one submission (the chromosomes of one multi-chromosome genome)
    have consecutive accession numbers; each submission is scored by its total
    length, and the longest is kept (ties: RefSeq, then newest). RefSeq copies of
    a GenBank record are dropped when that GenBank submission is chosen.
    """
    by_tax: dict[str, list[dict]] = {}
    for s in summaries:
        by_tax.setdefault(str(s.get("taxid", "")), []).append(s)
    kept = []
    for tax, recs in by_tax.items():
        recs = sorted(recs, key=lambda s: _acc_parts(s.get("accessionversion", "")))
        groups: list[list[dict]] = []
        for s in recs:
            pre, num = _acc_parts(s.get("accessionversion", ""))
            title = str(s.get("title", ""))
            if groups and PART_WORD.search(title):
                last = groups[-1][-1]
                lpre, lnum = _acc_parts(last.get("accessionversion", ""))
                # same submission (consecutive) AND same isolate/cultivar: only the
                # chromosome label differs; separate "complete genome" records of
                # different isolates are never merged
                if (pre == lpre and num - lnum == 1 and PART_WORD.search(str(last.get("title", "")))
                        and _title_key(title) == _title_key(str(last.get("title", "")))):
                    groups[-1].append(s)
                    continue
            groups.append([s])

        def score(g):
            total = sum(int(x.get("slen", 0) or 0) for x in g)
            refseq = g[0].get("accessionversion", "")[2:3] == "_"
            date = max(str(x.get("createdate", "")) for x in g)
            return (total, refseq, date)

        kept.extend(max(groups, key=score))
    return kept


def log(msg: str) -> None:
    print(msg, file=sys.stderr, flush=True)


def existing_accessions(*dirs: Path) -> set[str]:
    have = set()
    for d in dirs:
        if d.exists():
            have.update(p.stem for p in d.glob("*.gb"))
    return have


def _acc_parts(acc: str):
    m = re.match(r"^([A-Z]+_?[A-Z]*)(\d+)", acc)
    return (m.group(1), int(m.group(2))) if m else (acc, 0)


def assign_genome_ids(rows: list[dict]) -> None:
    """Group chromosomes of one multi-chromosome genome under one genome_id.

    Heuristic: records of the same organism and source that carry a
    chromosome label and have consecutive accession numbers belong to one
    submission, hence one genome. Single-record genomes get their own id.
    Check genome_id groups by eye for species with many accessions.
    """
    chrom_rows = [r for r in rows if r["chromosome"]]
    other = [r for r in rows if not r["chromosome"]]
    for r in other:
        r["genome_id"] = r["accession"].split(".")[0]
    chrom_rows.sort(key=lambda r: (r["organism"], r["source_db"], _acc_parts(r["accession"])))
    groups: list[list[dict]] = []
    for r in chrom_rows:
        pre, num = _acc_parts(r["accession"])
        if groups:
            last = groups[-1][-1]
            lpre, lnum = _acc_parts(last["accession"])
            if ((last["organism"], last["source_db"], lpre) == (r["organism"], r["source_db"], pre) and num - lnum == 1
                    and _title_key(last["definition"]) == _title_key(r["definition"])):
                groups[-1].append(r)
                continue
        groups.append([r])
    for g in groups:
        gid = g[0]["accession"].split(".")[0] + (f"-{g[-1]['accession'].split('.')[0]}" if len(g) > 1 else "")
        for r in g:
            r["genome_id"] = gid
    sizes: dict[str, int] = {}
    for r in rows:
        sizes[r["genome_id"]] = sizes.get(r["genome_id"], 0) + 1
    for r in rows:
        r["n_parts"] = sizes[r["genome_id"]]


def write_manifest(outdir: Path, min_features: int = 1, annotated_only: bool = False) -> int:
    rows = []
    for sub in ("gb", "gb_unannotated"):  # gb_unannotated: folders from older runs
        d = outdir / sub
        if not d.exists():
            continue
        for p in sorted(d.glob("*.gb")):
            try:
                info = parse_record(p.read_text(encoding="utf-8", errors="replace"))
            except Exception as e:  # keep going; flag the file
                log(f"  could not parse {p.name}: {e}")
                continue
            info["n_features"] = info["n_gene"] + info["n_CDS"] + info["n_tRNA"] + info["n_rRNA"]
            info["file"] = f"{sub}/{p.name}"
            rows.append(info)
    if not rows:
        return 0

    # Flag GenBank records that have a RefSeq copy in this same download
    mirrored = {r["refseq_identical_to"].split(".")[0] for r in rows if r["source_db"] == "RefSeq" and r["refseq_identical_to"]}
    for r in rows:
        r["has_refseq_copy_here"] = "yes" if r["source_db"] == "GenBank" and r["accession"].split(".")[0] in mirrored else "no"

    assign_genome_ids(rows)
    feats: dict[str, int] = {}
    for r in rows:
        feats[r["genome_id"]] = feats.get(r["genome_id"], 0) + r["n_features"]
    for r in rows:
        r["genome_annotation"] = "annotated" if feats[r["genome_id"]] >= min_features else "unannotated"

    cols = ["genome_id", "n_parts", "genome_annotation", "accession", "source_db", "n_features", "organism", "taxid", "group", "order", "family",
            "organelle", "chromosome", "length_bp", "topology", "n_gene", "n_CDS", "n_tRNA", "n_rRNA",
            "n_pseudo", "n_distinct_cds_genes", "refseq_identical_to", "has_refseq_copy_here", "has_sequence",
            "update_date", "definition", "cds_genes", "lineage", "file"]
    with open(outdir / "manifest.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in sorted(rows, key=lambda r: (r["group"], r["order"], r["family"], r["organism"], r["accession"])):
            w.writerow(r)
    if annotated_only:
        with open(outdir / "manifest_annotated.tsv", "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t", extrasaction="ignore")
            w.writeheader()
            for r in rows:
                if r["genome_annotation"] == "annotated":
                    w.writerow(r)
    return len(rows)


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(
        description="Fetch annotated organelle genomes from NCBI by taxonomy, organelle and RefSeq/GenBank source.",
        formatter_class=argparse.ArgumentDefaultsHelpFormatter,
    )
    ap.add_argument("--taxon", nargs="+", default=["Embryophyta"],
                    help="Taxon name(s) or NCBI taxid(s), e.g. Embryophyta, Asteraceae, 3398, txid4479")
    ap.add_argument("--exclude-taxon", nargs="*", default=[], help="Taxa to exclude")
    ap.add_argument("--organelle", choices=["mitochondrion", "plastid", "any"], default="mitochondrion")
    ap.add_argument("--source", choices=["both", "refseq", "genbank"], default="both",
                    help="RefSeq only (NC_ ...), GenBank/INSDC only, or both")
    ap.add_argument("--complete-only", action=argparse.BooleanOptionalAction, default=True,
                    help="Only records titled 'complete genome' or 'complete sequence'")
    ap.add_argument("--min-length", type=int, default=10000,
                    help="Minimum sequence length in bp (drops single-gene records); 0 = no limit")
    ap.add_argument("--min-features", type=int, default=1,
                    help="A genome (all its chromosomes together) with fewer gene/CDS/tRNA/rRNA features is "
                         "marked unannotated in the manifest")
    ap.add_argument("--annotated-only", action="store_true",
                    help="After download, write manifest_annotated.tsv listing only annotated genomes")
    ap.add_argument("--mindate", help="Earliest publication date, YYYY/MM/DD")
    ap.add_argument("--maxdate", help="Latest publication date, YYYY/MM/DD")
    ap.add_argument("--extra-term", help="Any extra Entrez clause, ANDed to the query")
    ap.add_argument("--max-records", type=int, default=0, help="Stop after this many hits (0 = all); for tests")
    ap.add_argument("--one-per-species", action="store_true",
                    help="Before downloading, keep one genome (the most complete submission) per species")
    ap.add_argument("--batch-size", type=int, default=50, help="Records per efetch request")
    ap.add_argument("--outdir", default="data/raw/organelle_genomes", help="Output folder")
    ap.add_argument("--email", default=os.environ.get("NCBI_EMAIL"), help="Your email (NCBI asks for it); or set NCBI_EMAIL")
    ap.add_argument("--api-key", default=os.environ.get("NCBI_API_KEY"), help="NCBI API key (faster); or set NCBI_API_KEY")
    ap.add_argument("--dry-run", action="store_true", help="Only print the query and hit counts")
    ap.add_argument("--manifest-only", action="store_true", help="Rebuild manifest.tsv from files already downloaded")
    args = ap.parse_args(argv)

    outdir = Path(args.outdir)
    gb_dir, un_dir = outdir / "gb", outdir / "gb_unannotated"

    if args.manifest_only:
        n = write_manifest(outdir, args.min_features, args.annotated_only)
        log(f"manifest.tsv rebuilt: {n} records")
        return

    if not args.email:
        log("Warning: no --email given. NCBI asks for one; set --email or the NCBI_EMAIL variable.")

    ez = Entrez(args.email, args.api_key)
    term = build_query(args)
    log(f"Query:\n  {term}")

    if args.dry_run:
        total = ez.count(term)
        log(f"Hits: {total}")
        if args.source == "both":
            rs = ez.count(f"({term}) AND refseq[filter]")
            log(f"  RefSeq: {rs}\n  GenBank/INSDC: {total - rs}")
        return

    hits = ez.count(term)
    log(f"Hits: {hits}")
    if hits == 0:
        return
    total = min(hits, args.max_records) if args.max_records else hits

    outdir.mkdir(parents=True, exist_ok=True)
    gb_dir.mkdir(exist_ok=True)

    uids = ez.esearch_uids(term, total)
    summaries = list(ez.esummary(uids))
    if args.one_per_species:
        summaries = pick_one_per_species(summaries)
        log(f"One genome per species: {len(summaries)} records kept "
            f"({len({s.get('taxid') for s in summaries})} species)")
    accs = [s.get("accessionversion") or s.get("caption") for s in summaries]
    accs = [a for a in accs if a]

    have = existing_accessions(gb_dir, un_dir)
    todo = [a for a in accs if a not in have]
    log(f"Already on disk: {len(accs) - len(todo)}; to download: {len(todo)}")

    n_new = 0
    for i in range(0, len(todo), args.batch_size):
        batch = todo[i:i + args.batch_size]
        text = ez.efetch_gb(batch)
        for rec in split_records(text):
            info = parse_record(rec)
            acc = info["accession"]
            (gb_dir / f"{acc}.gb").write_text(rec, encoding="utf-8")
            n_new += 1
        log(f"  downloaded {min(i + args.batch_size, len(todo))}/{len(todo)}")

    with open(outdir / "query.json", "w", encoding="utf-8") as fh:
        json.dump({
            "query": term,
            "arguments": {k: v for k, v in vars(args).items() if k not in ("api_key",)},
            "hits": hits,
            "retrieved": len(accs),
            "date_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        }, fh, indent=2)

    n = write_manifest(outdir, args.min_features, args.annotated_only)
    log(f"Done. New records: {n_new}. Manifest: {n} records -> {outdir / 'manifest.tsv'}")


if __name__ == "__main__":
    main()
