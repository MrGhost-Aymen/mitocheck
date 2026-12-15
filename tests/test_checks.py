"""Unit tests for the remnant and lineage checks added in 0.3.0 (no external tools needed)."""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
from mitocheck.report import issue_for, lineage_check, lineage_of  # noqa: E402


def test_remnant_flagged():
    lev, msg = issue_for("present, annotated", "annotated_disrupted", 0.17, 84, False, "", None, cov=0.53)
    assert lev == "CHECK" and "remnant" in msg


def test_remnant_not_flagged_when_relatives_keep_gene():
    _, msg = issue_for("present, annotated", "annotated_intact", 0.95, 84, False, "", None, cov=0.6)
    assert "remnant" not in msg


def test_lineage_of():
    assert lineage_of("angiosperm", "Poales") == "monocot"
    assert lineage_of("angiosperm", "Fabales") == "eudicot"
    assert lineage_of("angiosperm", "Nymphaeales") == "other_angiosperm"
    assert lineage_of("bryophyte", "Marchantiales") == "bryophyte"


def _calls(orders):
    return [{"status": "annotated_intact", "best_ref": f"g{i}|X|angiosperm|{o}|sp"} for i, o in enumerate(orders)]


def test_lineage_check_mismatch():
    own, share, n, top = lineage_check(_calls(["Brassicales"] * 19 + ["Poales"]), "angiosperm", "Poales")
    assert own == "monocot" and n == 20 and abs(share - 0.05) < 1e-9 and top == "eudicot"


def test_lineage_check_match():
    own, share, n, _ = lineage_check(_calls(["Poales"] * 12 + ["Arecales"] * 8), "angiosperm", "Poales")
    assert share == 1.0 and n == 20
