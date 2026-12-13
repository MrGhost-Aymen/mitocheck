"""Turn user input (GenBank or FASTA files) into the gb/ folder + manifest.tsv the pipeline reads.

Rules:
* one input file = one genome; every record (chromosome) in the file is a part of it
* GenBank records are kept as they are
* FASTA sequences are wrapped in a minimal, feature-free GenBank record, so the genome
  is treated as unannotated and every gene that is found is reported as present
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

from .pipeline.fetch_organelle_genomes import lineage_groups, parse_record, split_records

MANIFEST_COLS = ["genome_id", "n_parts", "genome_annotation", "accession", "source_db", "n_features",
                 "organism", "taxid", "group", "order", "family", "organelle", "chromosome", "length_bp",
                 "topology", "n_gene", "n_CDS", "n_tRNA", "n_rRNA", "n_pseudo", "n_distinct_cds_genes",
                 "refseq_identical_to", "has_refseq_copy_here", "has_sequence", "update_date", "definition",
                 "cds_genes", "lineage", "file"]


def safe_name(s: str) -> str:
    s = re.sub(r"[^A-Za-z0-9._-]+", "_", s).strip("_")
    return s or "genome"


def read_fasta(text: str) -> list[tuple[str, str, str]]:
    out, name, desc, seq = [], None, "", []
    for ln in text.splitlines():
        if ln.startswith(">"):
            if name is not None:
                out.append((name, desc, "".join(seq)))
            head = ln[1:].strip()
            name, _, desc = head.partition(" ")
            seq = []
        elif name is not None:
            seq.append(re.sub(r"[^A-Za-z]", "", ln))
    if name is not None:
        out.append((name, desc, "".join(seq)))
    return out


def fasta_to_genbank(name: str, desc: str, seq: str, organism: str, lineage: str, circular: bool,
                     organelle: str = "mitochondrion") -> str:
    seq = seq.lower()
    topo = "circular" if circular else "linear"
    lines = [
        f"LOCUS       {name} {len(seq)} bp    DNA     {topo} PLN 01-JAN-2000",
        f"DEFINITION  {desc or organism + ' ' + organelle + ', sequence from FASTA'}",
        f"ACCESSION   {name}",
        f"VERSION     {name}",
        "KEYWORDS    .",
        f"SOURCE      {organism} {organelle}",
        f"  ORGANISM  {organism}",
        f"            {lineage.rstrip('.')}.",
        "FEATURES             Location/Qualifiers",
        f"     source          1..{len(seq)}",
        f'                     /organism="{organism}"',
        f'                     /organelle="{organelle}"',
        "ORIGIN",
    ]
    for i in range(0, len(seq), 60):
        chunk = seq[i:i + 60]
        lines.append(f"{i + 1:>9} " + " ".join(chunk[j:j + 10] for j in range(0, len(chunk), 10)))
    lines.append("//")
    return "\n".join(lines) + "\n"


def stage(inputs: list[Path], work: Path, organism: str = "", lineage: str = "", group: str = "",
          order: str = "", family: str = "", circular: bool = True,
          organelle: str = "mitochondrion") -> tuple[Path, list[dict]]:
    """Write work/gb/*.gb and work/manifest.tsv; return the manifest path and its rows."""
    gbdir = work / "gb"
    gbdir.mkdir(parents=True, exist_ok=True)
    rows, used_ids, used_acc = [], set(), set()
    for path in inputs:
        text = path.read_text(encoding="utf-8", errors="replace")
        gid = safe_name(path.stem)
        k = 2
        while gid in used_ids:
            gid, k = f"{safe_name(path.stem)}_{k}", k + 1
        used_ids.add(gid)

        stripped = text.lstrip()
        if stripped.startswith("LOCUS"):
            records = split_records(text)
            is_fasta = False
        elif stripped.startswith(">"):
            org = organism or "Unknown organism"
            lin = lineage or "Eukaryota; Viridiplantae; Streptophyta; Embryophyta"
            records = [fasta_to_genbank(safe_name(n), d, s, org, lin, circular, organelle) for n, d, s in read_fasta(text)]
            is_fasta = True
        else:
            raise SystemExit(f"{path}: not a GenBank (LOCUS ...) or FASTA (>...) file")
        if not records:
            raise SystemExit(f"{path}: no records found")

        parts = []
        for rec in records:
            info = parse_record(rec)
            acc = safe_name(info["accession"])
            base, k = acc, 2
            while acc in used_acc:
                acc, k = f"{base}_{k}", k + 1
            used_acc.add(acc)
            info["accession"] = acc
            (gbdir / f"{acc}.gb").write_text(rec, encoding="utf-8")
            info["file"] = f"gb/{acc}.gb"
            info["genome_id"] = gid
            info["n_features"] = 0 if is_fasta else info["n_gene"] + info["n_CDS"] + info["n_tRNA"] + info["n_rRNA"]
            info["input_type"] = "fasta" if is_fasta else "genbank"
            if lineage and not is_fasta:
                info.update(lineage_groups([t.strip() for t in lineage.split(";") if t.strip()]))
            for key, val in (("group", group), ("order", order), ("family", family)):
                if val:
                    info[key] = val
            if organism and not is_fasta:
                info["organism"] = organism
            parts.append(info)
        n_feat = sum(p["n_features"] for p in parts)
        for p in parts:
            p["n_parts"] = len(parts)
            p["genome_annotation"] = "annotated" if n_feat > 0 else "unannotated"
            p["has_refseq_copy_here"] = "no"
            rows.append(p)

    manifest = work / "manifest.tsv"
    with open(manifest, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=MANIFEST_COLS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)
    return manifest, rows
