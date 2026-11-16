"""The fast N-1 (n1.py) against MATPOWER itself, outage by outage.

tests/data/n1_matpower/ holds MATPOWER 8.0's own answer to every branch outage
of the cases up to 300 buses (made in GNU Octave by tools/matpower_n1.m, stored
by tools/validate_n1.py --store). Kron must give the same verdict for every
outage (solved, the same buses cut off, or no solution) and the same voltages.
The larger cases are checked by tools/validate_n1.py; see docs/VALIDATION_N1.md."""
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import validate_n1 as v  # noqa: E402

DATA = Path(__file__).parent / "data"
CASES = sorted(f.stem for f in v.STORE.glob("*.npz") if not f.stem.endswith("_gen"))
# what tools/validate_n1.py measured, with room to spare: at Kron's default tolerance (a power
# mismatch of 1e-10 pu) the voltages are within 7e-10 pu; at 1e-8 pu within 1.3e-7 pu
LOOSE, TIGHT = 1e-6, 1e-8
NO_SOLUTION = {"case57": 1, "case300": 19}       # outages MATPOWER does not solve either


def test_there_is_a_reference():
    assert "case118" in CASES and "case300" in CASES


@pytest.mark.parametrize("name", CASES)
def test_every_outage_has_matpowers_verdict_and_voltages(name):
    text = (DATA / f"{name}.m").read_text()
    r = v.compare(text, name, v.stored(name))
    assert r["kron_only"] == [] and r["matpower_only"] == [] and r["other_cut"] == []
    assert len(r["neither"]) == NO_SOLUTION.get(name, 0)
    assert r["both"] + r["slack_only"] + len(r["neither"]) == r["outages"]
    assert r["worst"] < TIGHT
    assert r["base"] < TIGHT


@pytest.mark.parametrize("name", CASES)
def test_a_looser_tolerance_still_lands_within_1e_6(name):
    text = (DATA / f"{name}.m").read_text()
    assert v.compare(text, name, v.stored(name), tol=1e-8)["worst"] < LOOSE
