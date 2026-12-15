"""Turn classified gene calls into tables, a GFF3 of found loci and a self-contained HTML report."""
from __future__ import annotations

import csv
import html
import re
from collections import defaultdict
from importlib import resources
from pathlib import Path

from .cdscheck import check_genome
from .organelle import PROFILES

GENE_ORDER = PROFILES["mitochondrion"]["order"]

CATEGORY = {
    "annotated_intact": "present, annotated",
    "annotated_partial": "present, annotated",
    "annotated_gene_only": "present, annotated",
    "annotated_disrupted": "present, annotated (check)",
    "missed_by_annotation": "present, NOT annotated",
    "found_by_tblastn": "present, NOT annotated",
    "mislabelled": "annotated under another name",
    "annotated_pseudogene": "pseudogene or fragment",
    "unannotated_pseudogene": "pseudogene or fragment",
    "unannotated_fragment": "pseudogene or fragment",
    "annotated_unsupported": "annotated, no sequence support",
    "annotated_plastid_derived": "plastid-derived copy",
    "plastid_derived": "plastid-derived copy",
    "absent": "absent",
    "unverified": "absent",
}
WORKING = {"present (FASTA input)", "present, annotated", "present, annotated (check)", "present, NOT annotated",
           "annotated under another name"}
COLOURS = {
    "present, annotated": "#2e7d32", "present, annotated (check)": "#8bc34a",
    "present, NOT annotated": "#1565c0", "present (FASTA input)": "#2e7d32",
    "annotated under another name": "#6a1b9a", "pseudogene or fragment": "#ef6c00",
    "annotated, no sequence support": "#c62828", "plastid-derived copy": "#757575", "absent": "#eeeeee",
}


MONOCOT_ORDERS = {"Acorales", "Alismatales", "Petrosaviales", "Dioscoreales", "Pandanales", "Liliales", "Asparagales",
                  "Arecales", "Commelinales", "Zingiberales", "Poales"}
EARLY_ANGIOSPERM_ORDERS = {"Amborellales", "Nymphaeales", "Austrobaileyales", "Chloranthales", "Magnoliales", "Laurales",
                           "Canellales", "Piperales", "Ceratophyllales"}
# a genome is flagged when fewer of its genes than this best match reference proteins of its own lineage
# (about the 1st percentile of each lineage in the verified mitochondrial atlas); lineages with few
# reference genomes (gymnosperms, ferns, early angiosperms) are not judged
LINEAGE_MIN_SHARE = {"monocot": 0.15, "eudicot": 0.30, "bryophyte": 0.40}
LINEAGE_MIN_GENES = 15


def lineage_of(group: str, order: str) -> str:
    if group != "angiosperm":
        return group
    if order in MONOCOT_ORDERS:
        return "monocot"
    if not order or order in EARLY_ANGIOSPERM_ORDERS or order == "unknown":
        return "other_angiosperm"
    return "eudicot"


def lineage_check(calls: list[dict], group: str, order: str):
    """(share, n, most_common_other) for genes whose best reference comes from the genome's own lineage."""
    own = lineage_of(group or "", (order or "").strip())
    hits = []
    for c in calls:
        f = (c.get("best_ref") or "").split("|")
        if len(f) > 3 and c["status"] in ("annotated_intact", "missed_by_annotation", "mislabelled"):
            hits.append(lineage_of(f[2], f[3]))
    if not hits:
        return own, None, 0, ""
    others = [h for h in hits if h != own]
    top = max(set(others), key=others.count) if others else ""
    return own, sum(h == own for h in hits) / len(hits), len(hits), top


def read_tsv(path: Path) -> list[dict]:
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_expectations(organelle: str = "mitochondrion") -> dict:
    exp = defaultdict(dict)
    with resources.files("mitocheck.data").joinpath(PROFILES[organelle]["expectations"]).open(encoding="utf-8") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            exp[(r["level"], r["taxon"])][r["gene"]] = (int(r["n_genomes"]), float(r["working_frac"]))
    return exp


def pick_reference(exp: dict, family: str, order: str, group: str, min_n: int = 5):
    for level, taxon in (("family", family), ("order", order), ("group", group)):
        if taxon and (level, taxon) in exp:
            n = max(v[0] for v in exp[(level, taxon)].values())
            if n >= min_n:
                return level, taxon, exp[(level, taxon)]
    return None, None, {}


def issue_for(cat: str, status: str, frac, n, fasta_mode: bool, loci: str, cds=None,
              editing: bool = False, other_name: str = "", verified: bool = True, cov=None) -> tuple[str, str]:
    """(level, message) for one call; level is HIGH, CHECK, INFO or ''."""
    where = f" at {loci}" if loci else ""
    if (status in ("annotated_intact", "annotated_disrupted", "annotated_partial") and cov is not None and cov < 0.7
            and frac is not None and n >= 5 and frac <= 0.25):
        return "CHECK", (f"Annotated copy aligns over only {cov:.0%} of the protein, and only {frac:.0%} of {n} related "
                         "genomes keep a working copy: likely a remnant of a lost gene, check before counting it as present")
    if status == "annotated_disrupted" and cds:
        r = cds["ratio"]
        size = f" ({r:.0%} of the typical protein length)" if r is not None else ""
        if cds["verdict"] == "clean":
            return "", ""  # the annotated CDS is a clean full-length ORF: the alignment break is an artefact
        if cds["verdict"] == "somewhat short":
            return "CHECK", f"Annotated CDS is a clean ORF but somewhat short{size}: check the start and end"
        if cds["verdict"] == "short":
            return "CHECK", (f"Annotated CDS is a short ORF{size}: it may be a truncated gene or a pseudogene "
                             "(some genes, such as eudicot rpl2, are naturally truncated)")
        if editing:
            return "CHECK", ("Annotated CDS contains internal stop codons; in this lineage U-to-C RNA editing can "
                             "remove them: check against transcript data")
        return "HIGH", ("Annotated CDS contains internal stop codons or a length not divisible by 3: likely a "
                        "pseudogene annotated as a gene")
    if cat == "present, NOT annotated" and not fasta_mode:
        if not verified:
            return "HIGH", (f"Intact gene in the sequence{where} but no feature with this gene name: add it, or rename "
                            "the feature there (install BLAST+ to tell the two apart)")
        return "HIGH", f"Intact gene in the sequence{where} but no annotated feature: add it"
    if cat == "annotated under another name":
        return "HIGH", f"Intact gene{where} is annotated under another gene name{other_name}: rename it"
    if status == "annotated_plastid_derived":
        return "HIGH", "Annotated feature matches plastid proteins better than mitochondrial ones: likely a plastid-derived copy"
    if status == "annotated_unsupported":
        return "CHECK", "Annotated feature has no convincing protein match: check the feature"
    if status == "annotated_disrupted":
        return "CHECK", "Annotated gene shows a frameshift or stop in the protein alignment: check the CDS (RNA editing, intron boundaries or a pseudogene)"
    if fasta_mode and cat == "pseudogene or fragment" and frac is not None and n >= 5 and frac >= 0.9:
        return "CHECK", (f"Only a disrupted or partial match found{where}, but {frac:.0%} of {n} related genomes keep a "
                         "working copy: check this region (divergent gene ends, RNA editing or an assembly error)")
    if cat not in WORKING and frac is not None and n >= 5 and frac >= 0.9:
        what = {"absent": "No copy found", "pseudogene or fragment": "Only a disrupted or partial copy found",
                "plastid-derived copy": "Only a plastid-derived copy found"}.get(cat, "Not found as a working gene")
        return "HIGH", f"{what}, but {frac:.0%} of {n} related genomes keep a working copy: check assembly and annotation"
    if cat in WORKING and frac is not None and n >= 5 and frac <= 0.1:
        return "INFO", f"Working copy found, but only {frac:.0%} of {n} related genomes keep one: unusual, worth a look"
    return "", ""


def write_outputs(proc: Path, outdir: Path, rows_manifest: list[dict], tool_version: str, work: Path | None = None,
                  verified: bool = True, organelle: str = "mitochondrion") -> dict:
    calls = read_tsv(proc / "gene_status.tsv")
    quality = {r["genome_id"]: r for r in read_tsv(proc / "genome_quality.tsv")}
    fasta_ids = {r["genome_id"] for r in rows_manifest if r.get("input_type") == "fasta"}
    meta = {}
    for r in rows_manifest:
        m = meta.setdefault(r["genome_id"], {"organism": r["organism"], "group": r["group"], "order": r["order"],
                                              "family": r["family"], "accessions": [], "length": 0})
        m["accessions"].append(r["accession"])
        m["length"] += int(r["length_bp"] or 0)
    exp = load_expectations(organelle)

    # names of the features found at mislabelled loci (from the tblastn recheck)
    found_as = {}
    vfile = proc / "verify_disputed.tsv"
    if vfile.exists():
        for v in read_tsv(vfile):
            if v.get("verdict") == "annotated_other_name" and v.get("features_at_hit"):
                names = sorted({x.split(":", 1)[1] for x in v["features_at_hit"].split("; ") if ":" in x})
                found_as[(v["genome_id"], v["gene"])] = " (" + ", ".join(names) + ")"

    # translate the annotated CDS of genes whose alignment shows a frameshift or stop
    cds_checks = {}
    if work is not None:
        disrupted = defaultdict(set)
        for c in calls:
            if c["status"] == "annotated_disrupted":
                disrupted[c["genome_id"]].add(c["gene"])
        files = defaultdict(list)
        for r in rows_manifest:
            files[r["genome_id"]].append(work / r["file"])
        for gid, genes in disrupted.items():
            try:
                cds_checks[gid] = check_genome(files[gid], genes, organelle)
            except Exception as ex:  # never let the check stop the report
                print(f"[mitocheck] CDS check skipped for {gid}: {ex}")

    out_rows, issues, gff = [], [], []
    by_genome = defaultdict(dict)
    for c in calls:
        gid, gene, status = c["genome_id"], c["gene"], c["status"]
        fasta_mode = gid in fasta_ids
        cat = CATEGORY.get(status, status)
        if fasta_mode and cat == "present, NOT annotated":
            cat = "present (FASTA input)"
        m = meta.get(gid, {})
        level, taxon, ref = pick_reference(exp, m.get("family", ""), m.get("order", ""), m.get("group", ""))
        n, frac = ref.get(gene, (0, None))
        loci = c.get("loci", "")
        cds = cds_checks.get(gid, {}).get(gene)
        editing = m.get("group") == "fern_lycophyte" or "cerot" in (m.get("order") or "").lower()
        try:
            cov = float(c.get("cov") or "nan")
            cov = None if cov != cov else cov
        except ValueError:
            cov = None
        lev, msg = issue_for(cat, status, frac, n, fasta_mode, loci, cds, editing, found_as.get((gid, gene), ""),
                             verified, cov)
        if status == "annotated_disrupted" and cds and cds["verdict"] == "clean":
            cat = "present, annotated"
        row = {"genome_id": gid, "organism": m.get("organism", c.get("organism", "")), "gene": gene,
               "status": status, "category": cat, "coverage": c.get("cov", ""), "positives": c.get("pos", ""),
               "frameshifts": c.get("fs", ""), "stops": c.get("st", ""), "plastid_like_frac": c.get("plastid_like_frac", ""),
               "loci": loci, "compared_to": f"{level}:{taxon}" if level else "",
               "relatives_n": n or "", "relatives_working_frac": "" if frac is None else f"{frac:.3f}",
               "annotated_cds_check": "" if not cds else (f"{cds['verdict']}; {cds['aa_len']} aa"
                                                          + (f", {cds['ratio']:.2f} of reference" if cds['ratio'] else "")
                                                          + (f", {cds['internal_stops']} internal stop(s)" if cds['internal_stops'] else "")),
               "issue_level": lev, "issue": msg}
        out_rows.append(row)
        by_genome[gid][gene] = row
        if lev:
            issues.append(row)
        if cat in ("present (FASTA input)", "present, NOT annotated", "present, annotated", "present, annotated (check)",
                   "annotated under another name") and loci:
            for k, locus in enumerate(x for x in loci.split(";") if x):
                mm = re.match(r"(.+):(\d+)-(\d+):([+-])$", locus)
                if mm:
                    seqid, s, e, strand = mm.groups()
                    gff.append(f"{seqid}\tmitocheck\tgene\t{s}\t{e}\t.\t{strand}\t.\t"
                               f"ID={gid}_{gene}_{k + 1};Name={gene};mitocheck_status={status}")

    # whole-genome check: do the genes look like those of the stated lineage?
    lineage = {}
    if organelle == "mitochondrion":
        per_genome = defaultdict(list)
        for c in calls:
            per_genome[c["genome_id"]].append(c)
        for gid, cs in per_genome.items():
            m = meta.get(gid, {})
            own, share, n_hits, top = lineage_check(cs, m.get("group", ""), m.get("order", ""))
            lineage[gid] = "" if share is None else f"{share:.2f} of {n_hits} genes ({own})"
            cut = LINEAGE_MIN_SHARE.get(own)
            if cut is not None and share is not None and n_hits >= LINEAGE_MIN_GENES and share < cut:
                row = {k: "" for k in (out_rows[0] if out_rows else {})}
                row.update({"genome_id": gid, "organism": m.get("organism", ""), "gene": "(whole genome)",
                            "status": "lineage_mismatch", "category": "", "issue_level": "HIGH",
                            "issue": (f"Only {share:.0%} of {n_hits} genes match reference proteins of the stated lineage "
                                      f"({own}) best; most others match {top}: the record may be misidentified or "
                                      "contaminated, check the source material")})
                issues.append(row)
                by_genome[gid]["(whole genome)"] = row

    cols = list(out_rows[0].keys()) if out_rows else []
    for name, data in (("mitocheck_calls.tsv", out_rows), ("mitocheck_issues.tsv", issues)):
        with open(outdir / name, "w", newline="", encoding="utf-8") as fh:
            w = csv.DictWriter(fh, fieldnames=cols, delimiter="\t")
            w.writeheader()
            w.writerows(sorted(data, key=lambda r: ({"HIGH": 0, "CHECK": 1, "INFO": 2, "": 3}[r["issue_level"]],
                                                    r["genome_id"], r["gene"])) if name.endswith("issues.tsv") else data)
    with open(outdir / "mitocheck_genes.gff3", "w", encoding="utf-8") as fh:
        fh.write("##gff-version 3\n")
        fh.write("\n".join(gff) + ("\n" if gff else ""))

    summary = []
    for gid in sorted(by_genome):
        genes = by_genome[gid]
        q = quality.get(gid, {})
        summary.append({
            "genome_id": gid, "organism": meta.get(gid, {}).get("organism", ""),
            "input": "FASTA" if gid in fasta_ids else "GenBank",
            "n_records": len(meta.get(gid, {}).get("accessions", [])), "length_bp": meta.get(gid, {}).get("length", ""),
            "core_genes_found": f"{q.get('core_found', '')}/{q.get('core_total', '')}", "completeness": q.get("completeness", ""),
            "working_genes": sum(1 for r in genes.values() if r["category"] in WORKING),
            "not_annotated": sum(1 for r in genes.values() if r["category"] == "present, NOT annotated"),
            "misnamed": sum(1 for r in genes.values() if r["category"] == "annotated under another name"),
            "high_issues": sum(1 for r in genes.values() if r["issue_level"] == "HIGH"),
            "check_issues": sum(1 for r in genes.values() if r["issue_level"] == "CHECK"),
            "compared_to": next((r["compared_to"] for r in genes.values() if r["compared_to"]), ""),
            "lineage_match": lineage.get(gid, ""),
        })
    with open(outdir / "mitocheck_summary.tsv", "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summary[0].keys()) if summary else ["genome_id"], delimiter="\t")
        w.writeheader()
        w.writerows(summary)

    write_html(outdir / "mitocheck_report.html", summary, by_genome, tool_version, organelle)
    return {"genomes": len(summary), "issues_high": sum(s["high_issues"] for s in summary)}


def write_html(path: Path, summary: list[dict], by_genome: dict, tool_version: str,
               organelle: str = "mitochondrion") -> None:
    e = html.escape
    prof = PROFILES[organelle]
    order = prof["order"]
    legend = "".join(f'<span class="lg"><i style="background:{c}"></i>{e(k)}</span>' for k, c in COLOURS.items())
    parts = [f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8"><title>mitocheck report</title>
<style>
body{{font-family:Arial,Helvetica,sans-serif;max-width:1100px;margin:24px auto;padding:0 16px;color:#222}}
h1{{font-size:22px}} h2{{font-size:18px;margin-top:36px;border-bottom:1px solid #ccc;padding-bottom:4px}}
table{{border-collapse:collapse;font-size:13px;margin:8px 0}} td,th{{border:1px solid #ddd;padding:4px 6px;text-align:left}}
th{{background:#f4f4f4}} .grid{{display:grid;grid-template-columns:repeat(9,1fr);gap:4px;max-width:720px}}
.cell{{font-size:12px;font-style:italic;text-align:center;padding:6px 2px;border-radius:4px;color:#fff}}
.cell.light{{color:#333}} .flag{{outline:3px solid #d50000;outline-offset:-3px}}
.lg{{display:inline-block;margin:0 12px 6px 0;font-size:12px}} .lg i{{display:inline-block;width:12px;height:12px;margin-right:4px;vertical-align:-1px;border:1px solid #bbb}}
.HIGH{{color:#b71c1c;font-weight:bold}} .CHECK{{color:#e65100;font-weight:bold}} .INFO{{color:#1565c0}}
.muted{{color:#666;font-size:12px}} .wrap{{overflow-x:auto}} .wrap table{{font-size:12px}}
</style></head><body>
<h1>mitocheck report</h1>
<p class="muted">mitocheck {e(tool_version)}, {e(organelle)} mode. Gene calls come from a miniprot search against {e(prof["ref_text"])};
"related genomes" are the verified calls of {e(prof["atlas_text"])}. A red outline marks a gene with a HIGH issue.</p>
<h2>Summary</h2><div class="wrap"><table><tr>"""]
    if summary:
        parts.append("".join(f"<th>{e(k)}</th>" for k in summary[0]) + "</tr>")
        for s in summary:
            parts.append("<tr>" + "".join(f"<td>{e(str(v))}</td>" for v in s.values()) + "</tr>")
    parts.append("</table></div>")
    for s in summary:
        gid = s["genome_id"]
        genes = by_genome[gid]
        parts.append(f"<h2>{e(s['organism'])} <span class='muted'>({e(gid)})</span></h2>")
        parts.append(f"<p class='muted'>{e(s['input'])} input, {s['n_records']} record(s), {s['length_bp']} bp; "
                     f"core genes {e(s['core_genes_found'])} ({e(s['completeness'])}); compared to {e(s['compared_to'] or 'no reference')}</p>")
        parts.append(f"<div>{legend}</div><div class='grid'>")
        for g in order:
            r = genes.get(g)
            if not r:
                continue
            col = COLOURS.get(r["category"], "#999")
            light = " light" if r["category"] == "absent" else ""
            flag = " flag" if r["issue_level"] == "HIGH" else ""
            tip = f"{r['category']} ({r['status']})" + (f"; relatives: {r['relatives_working_frac']} of {r['relatives_n']}" if r["relatives_n"] else "")
            parts.append(f"<div class='cell{light}{flag}' style='background:{col}' title='{e(tip)}'>{e(g)}</div>")
        parts.append("</div>")
        iss = [r for r in genes.values() if r["issue_level"]]
        if iss:
            iss.sort(key=lambda r: ({"HIGH": 0, "CHECK": 1, "INFO": 2}[r["issue_level"]], order.index(r["gene"]) if r["gene"] in order else 99))
            parts.append("<table><tr><th>Level</th><th>Gene</th><th>Finding</th></tr>")
            for r in iss:
                parts.append(f"<tr><td class='{r['issue_level']}'>{r['issue_level']}</td><td><i>{e(r['gene'])}</i></td><td>{e(r['issue'])}</td></tr>")
            parts.append("</table>")
        else:
            parts.append("<p>No issues found.</p>")
    parts.append("</body></html>")
    path.write_text("\n".join(parts), encoding="utf-8")
