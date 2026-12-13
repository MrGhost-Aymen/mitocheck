"""Translate annotated CDS features and judge them: clean full-length ORF, short ORF, or broken.

Used to resolve calls where the protein alignment shows a frameshift or stop but the gene is annotated:
most of these are alignment artefacts at intron or trans-splicing boundaries, some are short ORFs
annotated inside degraded genes, and a few are annotated pseudogenes.
"""
from __future__ import annotations

import re
import statistics
from collections import defaultdict
from importlib import resources
from pathlib import Path

from .organelle import PROFILES
from .pipeline.build_annotation_matrix import load_aliases, load_product_map, name_from_product, normalise

BASES = "TCAG"
AA = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
CODON = {a + b + c: AA[16 * i + 4 * j + k] for i, a in enumerate(BASES) for j, b in enumerate(BASES)
         for k, c in enumerate(BASES)}
COMP = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def translate(nt: str) -> str:
    nt = nt.upper()
    return "".join(CODON.get(nt[i:i + 3], "X") for i in range(0, len(nt) - len(nt) % 3, 3))


def parse_gb(text: str):
    """Yield (accession, sequence, [(key, location, qualifiers)]) per record."""
    for rec in text.split("\n//"):
        if "LOCUS" not in rec:
            continue
        m = re.search(r"^VERSION\s+(\S+)", rec, re.M) or re.search(r"^LOCUS\s+(\S+)", rec, re.M)
        acc = m.group(1) if m else ""
        seq = ""
        if "\nORIGIN" in rec:
            seq = re.sub(r"[^A-Za-z]", "", rec.split("\nORIGIN", 1)[1])
        feats, cur = [], None
        body = rec.split("\nFEATURES", 1)[1].split("\nORIGIN", 1)[0] if "\nFEATURES" in rec else ""
        for ln in body.splitlines()[1:]:
            if re.match(r"^ {5}\S", ln):
                key, loc = ln[5:21].strip(), ln[21:].strip()
                cur = [key, loc, {}, None]
                feats.append(cur)
            elif cur and ln.startswith(" " * 21):
                t = ln.strip()
                q = re.match(r'^/(\w+)(?:=(.*))?$', t)
                if q:
                    cur[3] = q.group(1)
                    cur[2].setdefault(q.group(1), []).append((q.group(2) or "").strip('"'))
                elif cur[3] is None:
                    cur[1] += t  # location continued
                else:
                    vals = cur[2][cur[3]]
                    vals[-1] = (vals[-1] + " " + t).strip('"')
        yield acc, seq, [(k, l, q) for k, l, q, _ in feats]


def extract(loc: str, acc: str, seqs: dict) -> str | None:
    """Sequence of a GenBank location (join/order/complement, remote parts within the genome)."""
    loc = loc.replace(" ", "")

    def walk(s: str) -> str | None:
        if s.startswith("complement(") and s.endswith(")"):
            r = walk(s[11:-1])
            return None if r is None else revcomp(r)
        if (s.startswith("join(") or s.startswith("order(")) and s.endswith(")"):
            inner = s[s.index("(") + 1:-1]
            parts, depth, cur = [], 0, ""
            for ch in inner:
                if ch == "," and depth == 0:
                    parts.append(cur)
                    cur = ""
                    continue
                depth += ch == "("
                depth -= ch == ")"
                cur += ch
            parts.append(cur)
            out = [walk(p) for p in parts]
            return None if any(o is None for o in out) else "".join(out)
        m = re.match(r"^(?:([A-Za-z0-9_.]+):)?<?(\d+)(?:\.\.>?(\d+))?$", s)
        if not m:
            return None
        src = m.group(1) or acc
        seq = seqs.get(src) or seqs.get(src.split(".")[0])
        if seq is None:
            return None
        a, b = int(m.group(2)), int(m.group(3) or m.group(2))
        return seq[a - 1:b]

    return walk(loc)


_REF_LEN: dict = {}


def reference_lengths(organelle: str = "mitochondrion") -> dict:
    if organelle not in _REF_LEN:
        lens = defaultdict(list)
        name, n = None, 0
        with resources.files("mitocheck.data").joinpath(PROFILES[organelle]["refs"]).open(encoding="utf-8") as fh:
            for ln in fh:
                if ln.startswith(">"):
                    if name:
                        lens[name].append(n)
                    g = ln[1:].split("|")[0].strip()
                    name, n = (None if g.startswith("ptd_") else g), 0
                else:
                    n += len(ln.strip())
            if name:
                lens[name].append(n)
        _REF_LEN[organelle] = {g: statistics.median(v) for g, v in lens.items()}
    return _REF_LEN[organelle]


def check_genome(gb_files: list[Path], genes: set[str], organelle: str = "mitochondrion") -> dict:
    """{gene: {"verdict", "aa_len", "ratio", "internal_stops"}} for the best annotated copy of each gene."""
    prof = PROFILES[organelle]
    alias, _, _ = load_aliases(Path(str(resources.files("mitocheck.data").joinpath(prof["aliases"]))))
    load_product_map(str(resources.files("mitocheck.data").joinpath(prof["product_map"])) if prof["product_map"] else None)
    records = [r for f in gb_files for r in parse_gb(f.read_text(encoding="utf-8", errors="replace"))]
    seqs = {acc: seq for acc, seq, _ in records}
    seqs.update({acc.split(".")[0]: seq for acc, seq, _ in records})
    ref = reference_lengths(organelle)
    best = {}
    for acc, _seq, feats in records:
        for key, loc, q in feats:
            if key != "CDS":
                continue
            g = None
            for v in q.get("gene", []):
                g = normalise(v, alias)
                if g:
                    break
            if not g:
                for v in q.get("product", []):
                    g = name_from_product(v, alias)
                    if g:
                        break
            if g not in genes:
                continue
            nt = extract(loc, acc, seqs)
            if not nt:
                continue
            aa = translate(nt)
            stops = aa[:-1].count("*")
            aa_len = len(aa) - (1 if aa.endswith("*") else 0)
            ratio = aa_len / ref[g] if g in ref else None
            if len(nt) % 3 or stops:
                verdict = "broken"
            elif ratio is not None and ratio < 0.70:
                verdict = "short"
            elif ratio is not None and ratio < 0.85:
                verdict = "somewhat short"
            else:
                verdict = "clean"
            rank = {"clean": 3, "somewhat short": 2, "short": 1, "broken": 0}[verdict]
            if g not in best or rank > best[g]["rank"]:
                best[g] = {"verdict": verdict, "aa_len": aa_len, "ratio": ratio, "internal_stops": stops,
                           "len_mult3": len(nt) % 3 == 0, "rank": rank}
    return best
