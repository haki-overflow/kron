"""Kron from Python: a thin wrapper that runs the C++ program and reads its results.

    import kron
    table = kron.n1("cases/case1354pegase.m")              # one row per outage (pandas)
    table, vm = kron.n1("tests/data/case118.m", voltages=True)   # and |V| per outage and bus

The program is looked for in the environment variable KRON_BIN, then in build/kron beside this
file, then on the PATH. Build it first: cmake -S . -B build && cmake --build build -j
"""
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

__all__ = ["n1", "program"]


def program():
    """The path of the `kron` program; FileNotFoundError, in plain words, when there is none."""
    here = Path(__file__).resolve().parent / "build" / "kron"
    for p in (os.environ.get("KRON_BIN"), here, shutil.which("kron")):
        if p and Path(p).exists():
            return str(p)
    raise FileNotFoundError("The kron program is not built. Run: cmake -S . -B build && "
                            "cmake --build build -j   (or set KRON_BIN to its path)")


def n1(case, threads=None, tol=1e-10, vmin=0.95, vmax=1.10, voltages=False, report=None,
       generators=False):
    """Exact AC N-1 on a MATPOWER case file: every branch out in turn and, with
    generators=True, every generator too (its rows follow the branches; element says which,
    branch_row is then the generator's row in the file and to_bus is empty).

    Returns a table with one row per outage: branch_row (the row in the file's branch matrix,
    from 1), from_bus, to_bus, status (OK / ISLANDED / NO SOLUTION), violations (buses outside
    vmin..vmax), min_v_pu, min_v_bus, loss_mw, overloads, lost_load_mw, buses_cut_off,
    newton_steps, factorizations, new_violations and new_overloads (those the base case does
    not already have), element (branch / generator).
    With voltages=True also returns |V| (pu) as an array, outages x buses in file order, NaN
    where a bus is cut off or the outage has no solution.
    report: a path; the HTML report (a page to open in a browser) is written there.
    Raises RuntimeError with the program's message when the case cannot be solved as given."""
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp) / "n1.csv"
        cmd = [program(), "n1", str(case), "--tol", repr(tol), "--vmin", repr(vmin),
               "--vmax", repr(vmax), "--out", str(out), "--top", "0"]
        if threads:
            cmd += ["--threads", str(int(threads))]
        if voltages:
            cmd += ["--voltages", tmp]
        if report:
            cmd += ["--report", str(report)]
        if generators:
            cmd += ["--generators"]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError(r.stderr.strip().splitlines()[0] if r.stderr.strip() else "kron failed")
        table = pd.read_csv(out)
        if not voltages:
            return table
        parts = []                                        # branches, then generators
        for f in sorted(Path(tmp).glob("*.vm.f64"), key=lambda f: f.name.endswith("_gen.1.vm.f64")):
            rows = int((table["element"] == ("generator" if "_gen.1." in f.name else "branch")).sum())
            parts.append(np.fromfile(f).reshape(rows + 1, -1)[1:])   # the first row is the base case
        return table, np.vstack(parts)
