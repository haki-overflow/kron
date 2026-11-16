"""Generator Q limits (solver.solve_with_qlimits) around the unchanged solver."""
import numpy as np
import pytest

from gridcore import CASES
from solver import solve_with_qlimits
from solver import solve_loadflow


@pytest.mark.parametrize("name", list(CASES))
def test_no_limits_gives_identical_results(name):
    bus, lines = CASES[name]
    r0, f0, ok0, _ = solve_loadflow(bus, lines)
    r1, f1, ok1, _, _, log = solve_with_qlimits(bus, lines)
    assert ok0 and ok1 and log == []
    assert np.array_equal(r0.to_numpy(), r1.to_numpy())
    assert np.array_equal(f0.to_numpy(), f1.to_numpy())


def _case14(qmax_bus3):
    from pathlib import Path

    import formats
    import gridcore
    c = formats.read_case("case14.m", (Path(__file__).parent / "data" / "case14.m").read_text())
    b, l, probs, _ = gridcore.prep_case(c["bus"], c["lines"], dict(
        base=c["base"], taps=True, shunts=True, qlim=True))
    assert probs == []
    b.loc[2, "Qmax"] = qmax_bus3
    return b, l


def test_a_generator_at_its_q_limit_switches_from_pv_to_pq():
    # IEEE 14: the generator at bus 3 needs 0.2508 pu to hold 1.01 pu; give it 0.15.
    # Bus 2 then has to make up for it, passes its own 0.50 and switches as well.
    b, l = _case14(0.15)
    res, flows, ok, _, after, log = solve_with_qlimits(b, l)
    assert ok and [(int(x["Bus"]), x["Action"]) for x in log] == [(3, "PV → PQ"), (2, "PV → PQ")]
    qg = (res["Q_inj"] + b["Qd"]).to_numpy()
    v = res["V (pu)"].to_numpy()
    for i in (1, 2):                                       # rows of buses 2 and 3
        assert qg[i] == pytest.approx(b["Qmax"].iloc[i], abs=1e-7)   # held at the limit
        assert v[i] < b["V"].iloc[i]                       # so the voltage sags below the setpoint
        assert after["Type"].iloc[i] == "PQ" and b["Type"].iloc[i] == "PV"   # input not touched
    pv = (after["Type"] == "PV").to_numpy()                # the others still hold their voltage
    assert pv.sum() == 2 and np.allclose(v[pv], b["V"].to_numpy()[pv], atol=1e-9)
    assert (qg[pv] <= b["Qmax"].to_numpy()[pv] + 1e-9).all()


def test_a_limit_that_does_not_bind_changes_nothing():
    b, l = _case14(0.40)                                   # the case's own limit: 0.2508 fits
    r0 = solve_loadflow(b, l)[0]
    r1, _, ok, _, _, log = solve_with_qlimits(b, l)
    assert ok and log == [] and np.array_equal(r0.to_numpy(), r1.to_numpy())
