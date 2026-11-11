"""gridcore: one line out, and the problems prep_case names in the data."""

import pandas as pd
import pytest

import gridcore
from gridcore import CASES

CFG = dict(method="Newton-Raphson", base=100.0, vmin=0.95, vmax=1.10,
           tol=1e-8, taps=False, shunts=False, qlim=False)


def test_outage_is_the_case_without_that_line():
    b, l, _, _ = gridcore.prep_case(*CASES["5-bus (demo)"], CFG)
    res, flows, ok, _, cut = gridcore.outage(b, l, 0)
    assert ok and len(flows) == len(l) - 1 and len(cut) == 0


def _probs(bus, lines):
    return gridcore.prep_case(bus, lines, CFG)[2]


B5, L5 = CASES["5-bus (demo)"]


def test_problem_no_slack():
    bus = B5.assign(Type=["PQ"] + list(B5["Type"][1:]))
    assert _probs(bus, L5) == ["No Slack bus: set exactly one bus Type to Slack."]


def test_problem_two_slacks():
    bus = B5.assign(Type=["Slack", "Slack"] + list(B5["Type"][2:]))
    assert _probs(bus, L5) == [
        "More than one Slack bus (buses 1, 2); exactly one required."]


def test_problem_zero_impedance():
    # v2.3: only R = X = 0 is refused; X < 0 (series capacitor) and X = 0 with R > 0 are fine
    lines = L5.assign(R=[0.0] + list(L5["R"][1:]), X=[0.0] + list(L5["X"][1:]))
    assert _probs(B5, lines) == [
        "Series impedance must not be zero: R = X = 0 on lines 1-2. Give X a small value "
        "(such as 0.0001) or join the two buses."]
    assert _probs(B5, lines.assign(InService=[0] + [1] * 6)) == []    # out of service
    assert _probs(B5, L5.assign(X=[0.0] + list(L5["X"][1:]))) == []    # R = 0.02 only
    assert _probs(B5, L5.assign(X=[-0.06] + list(L5["X"][1:]))) == []  # series capacitor


def test_problem_line_to_missing_bus():
    extra = pd.DataFrame([dict(From=2, To=9, R=0.01, X=0.1, B=0.0, Tap=1.0)])
    lines = pd.concat([L5, extra], ignore_index=True)
    assert _probs(B5, lines) == [
        "Lines reference buses that do not exist (buses run from 1 to N in "
        "row order): row 8: To = 9"]


def test_problem_disconnected():
    keep = ~(((L5["From"] == 4) & (L5["To"] == 5)) |
             ((L5["From"] == 2) & (L5["To"] == 5)))
    assert _probs(B5, L5[keep].reset_index(drop=True)) == [
        "Network is disconnected: buses 5 have no path to a Slack bus. Connect them, "
        "or make one of them the Slack bus of its own island."]


def test_problem_no_lines_yet():
    # a new drawing: one bus, an empty line table with no columns at all
    bus = B5.iloc[:1].reset_index(drop=True)
    assert _probs(bus, pd.DataFrame()) == [
        "There are no lines: add at least one line between two buses."]


def test_problem_no_buses():
    assert _probs(pd.DataFrame(), L5)[0] == "There are no buses: every row needs a Type."
