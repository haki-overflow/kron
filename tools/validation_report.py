"""Validation report: Kron against MATPOWER on every reference case.

For each MATPOWER case in tests/data/reference_pf.json (MATPOWER's answers,
made with PYPOWER by tools/reference_pf.py) it solves the case the way the
app does and measures the largest difference: bus |V| and angle (AC load
flow), angle (DC load flow), and P and Q of every generator in service.
    python tools/validation_report.py            print the table
    python tools/validation_report.py --write    also write docs/VALIDATION.md
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import formats  # noqa: E402
import gridcore  # noqa: E402
from solver import dc_loadflow, solve_loadflow  # noqa: E402

DATA = ROOT / "tests" / "data"
REF = json.loads((DATA / "reference_pf.json").read_text())
CFG = dict(method="Newton-Raphson", base=100.0, vmin=0.95, vmax=1.10, tol=1e-10,
           taps=True, shunts=True, qlim=False)


def _at(ref, key, nums):
    """Reference values in Kron's bus order (matched by bus number)."""
    at = dict(zip(ref["bus"], ref[key]))
    return np.array([at[n] for n in nums], float)


def measure(name):
    """One row of the report: the case's size, Newton-Raphson iterations and
    time, and the largest difference from MATPOWER in each quantity."""
    ref = REF[name]
    text = (DATA / f"{name}.m").read_text()
    c = formats.read_case(f"{name}.m", text)
    b, l, probs, _ = gridcore.prep_case(c["bus"], c["lines"], dict(CFG, base=c["base"]))
    assert not probs, probs
    best = np.inf
    for _ in range(5):          # the fastest of five, as a timing
        t = time.perf_counter()
        res, flows, ok, hist = solve_loadflow(b, l, "Newton-Raphson", 1e-10)
        best = min(best, time.perf_counter() - t)
    dc = dc_loadflow(b, l)[0]
    case, _ = formats.read_matpower_model(text, name)
    g = gridcore.solve_case(case, tol=1e-10)["gen"]
    known = np.array([q is not None for q in ref["qg"]])
    gens = np.array(ref["gen"])
    return dict(
        case=name, buses=len(b), branches=len(l), gens=int(case.gen["in_service"].sum()),
        ok=bool(ok), iterations=len(hist) - 1, ms=best * 1000,
        v=np.abs(res["V (pu)"].to_numpy() - _at(ref, "vm", b["Num"])).max(),
        angle=np.abs(res["Angle (deg)"].to_numpy() - _at(ref, "va", b["Num"])).max(),
        dc=np.abs(dc["Angle (deg)"].to_numpy() - _at(ref, "va_dc", b["Num"])).max(),
        p=np.abs(g.loc[gens, "p"].to_numpy() - ref["pg"]).max(),
        q=np.abs(g.loc[gens[known], "q"].to_numpy()
                 - np.array(ref["qg"], dtype=object)[known].astype(float)).max())


TOL = dict(v=1e-9, angle=1e-7, dc=1e-8, p=1e-6, q=1e-6)   # what tests/test_reference.py demands


def markdown(rows):
    """docs/VALIDATION.md: how the check is made and the table."""
    def e(x):   # 1.3e−9, not 1.3e-09
        m, x = f"{x:.1e}".split("e")
        return f"{m}e{int(x)}".replace("-", "−")
    head = ("| Case | Buses | Branches | Generators | NR iterations | Solve (ms) | max Δ\\|V\\| (pu) "
            "| max Δangle (°) | max Δangle DC (°) | max ΔP gen (MW) | max ΔQ gen (MVAr) |\n"
            "|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|\n")
    body = "".join(
        f"| {r['case']} | {r['buses']} | {r['branches']} | {r['gens']} | {r['iterations']} | "
        f"{r['ms']:.1f} | {e(r['v'])} | {e(r['angle'])} | {e(r['dc'])} | {e(r['p'])} | {e(r['q'])} |\n"
        for r in rows)
    worst = {k: max(r[k] for r in rows) for k in TOL}
    return f"""# Validation: Kron against MATPOWER

Kron's load flow is checked against MATPOWER, the reference open-source power-flow tool,
on {len(rows)} standard MATPOWER cases from 9 to 118 buses. Made by `tools/validation_report.py`;
the same comparison runs in the test suite (`tests/test_reference.py`) on every push.

## How

- **Reference.** MATPOWER's own algorithms (`runpf`, Newton-Raphson to 1e−11, and `rundcpf`),
  run through PYPOWER, its Python port, on the very same `.m` files Kron reads
  (`tools/reference_pf.py`, stored in `tests/data/reference_pf.json`). PYPOWER is a
  development tool only; Kron does not use it.
- **Kron.** Each case is read from its `.m` file with taps and shunts on and solved
  with its sparse Newton-Raphson to 1e−10 (AC) and its DC load flow. Generator P and Q come from
  the element model (`gridcore.solve_case`), shared between the units of a bus as MATPOWER does.
- **Measured.** The largest difference over all buses (|V|, angle, DC angle) and over all
  generators in service (P, Q). Solve time is the fastest of five runs of the AC load flow on
  one core, with the case already read.

## Results

{head}{body}
Largest difference over every case: |V| {e(worst['v'])} pu, angle {e(worst['angle'])}°,
DC angle {e(worst['dc'])}°, generator P {e(worst['p'])} MW and Q {e(worst['q'])} MVAr.
The reference file stores angles to 1e−10° and powers to 1e−8 MW, so differences of that
size are the rounding of the stored answers: Kron and MATPOWER agree to round-off.
The test suite fails above |V| 1e−9 pu, angle 1e−7°, DC angle 1e−8°, P and Q 1e−6.

## Notes

- Generators with infinite Q limits: PYPOWER gives no Q (NaN) there, MATPOWER 6+ puts finite
  stand-ins; such a generator is alone at its bus and takes the bus's Q, which the tests check
  against the bus instead.
- Cases above 118 buses (case300, case1354pegase, case2383wp) matched just as closely up to
  v3.3 and were taken out of the suite in v3.4; they come back with the benchmark.
"""


if __name__ == "__main__":
    rows = [measure(n) for n in REF if n != "source"]
    for r in rows:
        print(f"{r['case']:16} {r['buses']:4} buses  NR {r['iterations']} its {r['ms']:6.1f} ms  "
              f"|V| {r['v']:.1e}  angle {r['angle']:.1e}  DC {r['dc']:.1e}  "
              f"P {r['p']:.1e}  Q {r['q']:.1e}")
    bad = [f"{r['case']} {k}" for r in rows for k, lim in TOL.items() if not r[k] < lim]
    if bad or not all(r["ok"] for r in rows):
        sys.exit("outside the tolerances: " + ", ".join(bad))
    if "--write" in sys.argv:
        (ROOT / "docs" / "VALIDATION.md").write_text(markdown(rows))
        print("wrote docs/VALIDATION.md")
