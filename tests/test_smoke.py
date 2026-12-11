"""Smoke test: Marchantia mitogenome (NC_001660.1, Marchantia paleacea in current NCBI taxonomy), as GenBank and as FASTA.

Run:  python -m pytest tests/  (or: python tests/test_smoke.py)
Needs miniprot on PATH.
"""
import csv
import re
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
from mitocheck.cli import main  # noqa: E402

GB = HERE / "data" / "NC_001660.1.gb"


def calls(outdir):
    with open(outdir / "mitocheck_calls.tsv", encoding="utf-8") as fh:
        return {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}


def test_genbank(tmp_path):
    out = tmp_path / "gb"
    assert main(["run", str(GB), "-o", str(out)]) == 0
    for f in ("mitocheck_calls.tsv", "mitocheck_issues.tsv", "mitocheck_summary.tsv",
              "mitocheck_report.html", "mitocheck_genes.gff3"):
        assert (out / f).exists(), f
    c = calls(out)
    assert len(c) == 44
    assert c["cox1"]["category"].startswith("present")
    # liverwort nad7 is a known pseudogene (Groth-Malonek et al. 2007)
    assert c["nad7"]["category"] in ("pseudogene or fragment", "present, annotated (check)")


def test_fasta(tmp_path):
    text = GB.read_text()
    seq = re.sub(r"[^A-Za-z]", "", text.split("\nORIGIN", 1)[1].split("\n//", 1)[0])
    fa = tmp_path / "marchantia.fasta"
    fa.write_text(">marchantia_mt\n" + seq + "\n")
    out = tmp_path / "fa"
    assert main(["run", str(fa), "-o", str(out), "--organism", "Marchantia paleacea",
                 "--group", "bryophyte", "--order", "Marchantiales", "--family", "Marchantiaceae"]) == 0
    c = calls(out)
    assert c["cox1"]["category"] == "present (FASTA input)"
    assert c["atp1"]["category"] == "present (FASTA input)"
    # a complete genome with nothing wrong must not raise a flood of HIGH findings
    assert sum(1 for r in c.values() if r["issue_level"] == "HIGH") <= 3


if __name__ == "__main__":
    import tempfile
    for t in (test_genbank, test_fasta):
        d = Path(tempfile.mkdtemp())
        t(d)
        print(t.__name__, "ok")
        shutil.rmtree(d, ignore_errors=True)
