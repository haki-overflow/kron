"""Generator Q limits (qlimits.py) around the unchanged solver."""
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
