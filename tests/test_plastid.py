"""Smoke test for plastid mode: Arabidopsis thaliana plastome (NC_000932.1), as GenBank and as FASTA.

Run:  python -m pytest tests/  (or: python tests/test_plastid.py)
Needs miniprot on PATH (and tblastn for the verification step).
"""
import csv
import re
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "src"))
from mitocheck.cli import main  # noqa: E402

GB = HERE / "data" / "NC_000932.1.gb"
# genes of the 85-gene plastid set that Arabidopsis lacks (chl genes and psaM/ycf12 lost in
# angiosperms; rpl21 not a plastid gene in seed plants; infA lost in Brassicaceae)
EXPECTED_ABSENT = {"psaM", "ycf12", "rpl21", "chlB", "chlL", "chlN", "infA"}


def calls(outdir):
    with open(outdir / "mitocheck_calls.tsv", encoding="utf-8") as fh:
        return {r["gene"]: r for r in csv.DictReader(fh, delimiter="\t")}


def test_plastid_genbank(tmp_path):
    out = tmp_path / "gb"
    assert main(["run", str(GB), "--organelle", "plastid", "-o", str(out)]) == 0
    c = calls(out)
    assert len(c) == 85
    for g in ("rbcL", "psbA", "matK", "ndhF", "rpoC2"):
        assert c[g]["category"].startswith("present"), g
    assert {g for g, r in c.items() if r["status"] == "absent"} == EXPECTED_ABSENT
    assert not any(r["issue_level"] == "HIGH" for r in c.values())


def test_plastid_fasta(tmp_path):
    text = GB.read_text()
    seq = re.sub(r"[^A-Za-z]", "", text.split("\nORIGIN", 1)[1].split("\n//", 1)[0])
    fa = tmp_path / "arabidopsis_cp.fasta"
    fa.write_text(">arabidopsis_cp\n" + seq + "\n")
    out = tmp_path / "fa"
    assert main(["run", str(fa), "--organelle", "plastid", "-o", str(out), "--organism", "Arabidopsis thaliana",
                 "--group", "angiosperm", "--order", "Brassicales", "--family", "Brassicaceae"]) == 0
    c = calls(out)
    assert c["rbcL"]["category"] == "present (FASTA input)"
    assert sum(1 for r in c.values() if r["issue_level"] == "HIGH") <= 3


if __name__ == "__main__":
    import tempfile
    for t in (test_plastid_genbank, test_plastid_fasta):
        d = Path(tempfile.mkdtemp())
        t(d)
        print(t.__name__, "ok")
        shutil.rmtree(d, ignore_errors=True)
