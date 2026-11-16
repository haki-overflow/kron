"""Kron's N-1 against MATPOWER itself, outage by outage.

The reference is made by tools/matpower_n1.m (MATPOWER 8.0 in Octave): for every
branch of a case, MATPOWER's own answer with that branch out. This script solves
the same outages with Kron on the same `.m` file and compares:
  verdict   solved, solved with buses cut off (the same buses?), or no solution
  voltage   the largest difference in |V| over the buses still supplied

    python tools/validate_n1.py REFERENCE_DIR MATPOWER_DATA_DIR [case ...]
        --write   write docs/VALIDATION_N1.md (docs/VALIDATION_CPP.md with --engine)
        --engine KRON   check the C++ program (the path of the built `kron`) instead of
                  the Python engine
        --generators    with --engine: generator outages instead of branch outages (the
                  reference made with WHAT=gen tools/matpower_n1.sh); writes
                  docs/VALIDATION_GEN.md
        --store   keep the reference of the small cases in tests/data/n1_matpower/
                  (what the tests check on every push); with --generators as <case>_gen.npz
"""
import argparse
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
import formats  # noqa: E402
import gridcore  # noqa: E402
import n1  # noqa: E402

STORE = ROOT / "tests" / "data" / "n1_matpower"
SMALL = 300          # cases up to this many buses are stored for the test suite
CASES = ["case9", "case14", "case24_ieee_rts", "case30", "case39", "case57", "case118",
         "case300", "case1354pegase", "case2383wp", "case2869pegase", "case9241pegase"]


def reference(ref_dir, name):
    """(k, success, vm) from the parts matpower_n1.m wrote: k the branch rows
    (1-based, 0 = base case), vm one row of |V| per k (NaN = not supplied)."""
    ks, ok, vm = [], [], []
    for meta in sorted(Path(ref_dir).glob(f"{name}.*.meta.csv")):
        m = np.loadtxt(meta, delimiter=",", skiprows=1, ndmin=2)
        v = np.fromfile(str(meta).replace(".meta.csv", ".vm.f64"))
        ks.append(m[:, 0].astype(int))
        ok.append(m[:, 1] != 0)
        vm.append(v.reshape(len(m), -1))
    if not ks:
        return None
    ks, ok, vm = np.concatenate(ks), np.concatenate(ok), np.vstack(vm)
    o = np.argsort(ks)
    return ks[o], ok[o], vm[o]


def stored(name):
    """The reference kept in the repository (small cases), or None."""
    f = STORE / f"{name}.npz"
    if not f.exists():
        return None
    d = np.load(f)
    return d["k"], d["success"], d["vm"]


def grid_of(text, name):
    c = formats.read_case(f"{name}.m", text)
    b, l, probs, _ = gridcore.prep_case(c["bus"], c["lines"], dict(
        base=c["base"], taps=True, shunts=True, qlim=False))
    if probs:
        raise ValueError(f"{name}: {probs}")
    return b, l, n1.Grid(b, l, False)


def compare(text, name, ref, tol=None):
    """One row of the report. Kron's bus and branch rows are the file's rows.
    tol: Kron's stopping tolerance (largest power mismatch, pu); None = its default."""
    ks, ok_ref, vm_ref = ref
    default = n1.TOL
    n1.TOL = tol or default
    try:
        b, l, grid = grid_of(text, name)
        return _compare(b, l, grid, name, ks, ok_ref, vm_ref)
    finally:
        n1.TOL = default


def _compare(b, l, grid, name, ks, ok_ref, vm_ref):
    if vm_ref.shape[1] != len(b) or ks.max() > len(l):
        raise ValueError(f"{name}: the reference has {vm_ref.shape[1]} buses, Kron {len(b)}")
    r = dict(case=name, buses=len(b), outages=int((ks > 0).sum()), split=0, both=0, worst=0.0,
             worst_k=0, kron_only=[], matpower_only=[], neither=[], other_cut=[], slack_only=0,
             base=np.nan)
    t0 = time.perf_counter()
    for k, ok, vm in zip(ks, ok_ref, vm_ref):
        if k == 0:                                   # the base case
            if grid.Vb is not None and ok:
                r["base"] = float(np.abs(grid.Vb - vm).max())
            continue
        try:
            V, _, cut = grid.outage(k - 1)
            mine = True
        except Exception:
            mine = False
        if mine and not ok and len(cut) == len(b) - 1:
            r["slack_only"] += 1                     # nothing left to solve but the slack bus
            continue
        if not (mine and ok):
            r["kron_only" if mine else "matpower_only" if ok else "neither"].append(int(k))
            continue
        dark = np.zeros(len(b), bool)
        dark[cut] = True
        r["split"] += bool(len(cut))
        if not np.array_equal(dark, np.isnan(vm)):
            r["other_cut"].append(int(k))
            continue
        r["both"] += 1
        d = float(np.abs(V - vm)[~dark].max())
        if d > r["worst"]:
            r["worst"], r["worst_k"] = d, int(k)
    r["seconds"] = time.perf_counter() - t0
    return r


def compare_cpp(kron, mfile, name, ref, threads=None, generators=False):
    """compare() for the C++ program: it writes its answers in the layout of the
    reference (kron n1 --voltages), so the two tables are compared row by row.
    generators: its generator outages (k is then the row of the generator)."""
    ks, ok_ref, vm_ref = ref
    with tempfile.TemporaryDirectory() as tmp:
        cmd = [str(kron), "n1", str(mfile), "--voltages", tmp, "--top", "0"]
        cmd += ["--generators"] if generators else []
        t0 = time.perf_counter()
        out = subprocess.run(cmd + (["--threads", str(threads)] if threads else []),
                             capture_output=True, text=True)
        seconds = time.perf_counter() - t0
        if out.returncode:
            raise RuntimeError(f"{name}: kron failed: {out.stderr.strip()}")
        mine = reference(tmp, name + ("_gen" if generators else ""))
    kc, ok_c, vm_c = mine
    if not np.array_equal(kc, ks) or vm_c.shape != vm_ref.shape:
        raise ValueError(f"{name}: kron and the reference do not list the same outages")
    r = dict(case=name, buses=vm_ref.shape[1], outages=int((ks > 0).sum()), split=0, both=0,
             worst=0.0, worst_k=0, kron_only=[], matpower_only=[], neither=[], other_cut=[],
             slack_only=0, base=np.nan, seconds=seconds)
    for k, a, va, b, vb in zip(ks, ok_ref, vm_ref, ok_c, vm_c):
        if k == 0:
            r["base"] = float(np.abs(va - vb).max()) if a and b else np.nan
            continue
        if b and not a and np.isfinite(vb).sum() == 1:
            r["slack_only"] += 1
            continue
        if not (a and b):
            r["kron_only" if b else "matpower_only" if a else "neither"].append(int(k))
            continue
        dark = np.isnan(vb)
        r["split"] += bool(dark.any())
        if not np.array_equal(dark, np.isnan(va)):
            r["other_cut"].append(int(k))
            continue
        r["both"] += 1
        d = float(np.abs(va - vb)[~dark].max())
        if d > r["worst"]:
            r["worst"], r["worst_k"] = d, int(k)
    r["tight"] = r["worst"]
    return r


def e(x):
    return "-" if not np.isfinite(x) else f"{x:.1e}"


def some(ks):
    return "-" if not ks else f"{len(ks)} (rows {', '.join(map(str, ks[:6]))}{', ...' if len(ks) > 6 else ''})"


def report_cpp(rows):
    out = ["# Validation: the C++ engine against MATPOWER, outage by outage", "",
           "Made by `python tools/validate_n1.py REFERENCE_DIR MATPOWER_DATA_DIR --engine build/kron",
           "--write`. The reference is the one of [VALIDATION_N1.md](VALIDATION_N1.md): MATPOWER 8.0",
           "in GNU Octave on its own case files, every branch taken out in turn. The C++ program",
           "(`kron n1`) solves the same outages on the same files, to a power mismatch of 1e-10 pu.", "",
           "| Case | Buses | Outages | Split the grid | Solved by both | Largest \\|V\\| difference (pu) | Base case (pu) |",
           "|---|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        out.append(f"| {r['case']} | {r['buses']:,} | {r['outages']:,} | {r['split']:,} | "
                   f"{r['both']:,} | {e(r['worst'])} | {e(r['base'])} |")
    out += ["", "Where the two did not both give an answer, or cut off different buses:", "",
            "| Case | Only the slack bus left | Only Kron solved | Only MATPOWER solved | Neither solved | Different buses cut off |",
            "|---|---:|---|---|---|---|"]
    for r in rows:
        out.append(f"| {r['case']} | {r['slack_only'] or '-'} | {some(r['kron_only'])} | "
                   f"{some(r['matpower_only'])} | {some(r['neither'])} | {some(r['other_cut'])} |")
    out += ["", "Rows are branch rows of the case file, counted from 1. \"Only the slack bus left\": the",
            "outage cuts every other bus off, so there is nothing to solve.", ""]
    return "\n".join(out)


def report_gen(rows):
    out = ["# Validation: generator outages against MATPOWER", "",
           "Made by `python tools/validate_n1.py REFERENCE_DIR MATPOWER_DATA_DIR --engine build/kron",
           "--generators --write`. The reference: MATPOWER 8.0 in GNU Octave on its own case files,",
           "every generator in service switched off in turn and `runpf` run from the solved base case",
           "(`WHAT=gen tools/matpower_n1.sh`). The C++ program (`kron n1 --generators`) solves the same",
           "outages on the same files, to a power mismatch of 1e-10 pu.", "",
           "What a generator outage means in both: the generator's power is gone and the reference",
           "(slack) bus makes it up; a bus that loses its last generator stops holding its voltage (PV",
           "becomes PQ). When the reference bus itself loses its last generator, MATPOWER's `bustypes`",
           "says the first PV bus becomes the reference, but its `runpf` stops with an error; the",
           "reference script makes that change of bus types itself, so that MATPOWER solves the case",
           "its own rule describes. Kron applies the same rule. Those outages are the last column.", "",
           "| Case | Buses | Generator outages | Solved by both | Largest \\|V\\| difference (pu) | Neither solved | Only one solved | Reference bus moved |",
           "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        only = len(r["kron_only"]) + len(r["matpower_only"]) + len(r["other_cut"]) + r["slack_only"]
        out.append(f"| {r['case']} | {r['buses']:,} | {r['outages']:,} | {r['both']:,} | {e(r['worst'])} | "
                   f"{len(r['neither']) or '-'} | {only or '-'} | {r.get('moved', '-')} |")
    out += ["", "Kron itself has no second implementation of generator outages (the Python engine does",
            "branch outages only), so MATPOWER is the one check here.", ""]
    return "\n".join(out)


def slack_moves(mfile):
    """How many generator outages leave no reference bus with a generator (the reference
    then moves to the first PV bus): counted from the case file."""
    text = Path(mfile).read_text()
    c, _ = formats.read_matpower_model(text)
    on = c.gen[c.gen["in_service"].astype(bool)]
    slack = set(c.bus.loc[c.bus["slack"].astype(bool), "id"])
    at_slack = on[on["bus"].isin(slack)]
    return len(at_slack) if len(at_slack) == 1 else 0


def report(rows):
    out = ["# Validation: the Python engine against MATPOWER, outage by outage", "",
           "Made by `python tools/validate_n1.py --write`. The reference is MATPOWER 8.0 itself, run",
           "in GNU Octave by `tools/matpower_n1.m` on MATPOWER's own case files: every branch taken",
           "out in turn, the part of the grid still connected to a reference bus solved with `runpf`",
           "(Newton-Raphson to 1e-10 pu, generator Q limits off). Kron solves the same outages on the",
           "same files with its fast N-1 (`n1.py`).", "",
           "To reproduce: install GNU Octave, unpack MATPOWER 8.0, then for each case",
           "`tools/matpower_n1.sh MATPOWER_DIR OUT_DIR CASE PARTS` (about one part per 150 outages)",
           "and `python tools/validate_n1.py OUT_DIR MATPOWER_DIR/data --write`. MATPOWER needs about",
           "an hour on four cores for the 9,241-bus case.", "",
           "Kron stops when the largest power mismatch is below a tolerance. The voltage columns show",
           "the largest difference in |V| from MATPOWER over every outage both solved and every bus",
           "still supplied, at a tolerance of 1e-8 pu and at Kron's default, 1e-10 pu.", "",
           "| Case | Buses | Outages | Split the grid | Solved by both | \\|V\\| difference, 1e-8 | \\|V\\| difference, 1e-10 |",
           "|---|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        out.append(f"| {r['case']} | {r['buses']:,} | {r['outages']:,} | {r['split']:,} | "
                   f"{r['both']:,} | {e(r['worst'])} | {e(r['tight'])} |")
    out += ["", "Where the two did not both give an answer, or cut off different buses:", "",
            "| Case | Only the slack bus left | Only Kron solved | Only MATPOWER solved | Neither solved | Different buses cut off |",
            "|---|---:|---|---|---|---|"]
    for r in rows:
        out.append(f"| {r['case']} | {r['slack_only'] or '-'} | {some(r['kron_only'])} | "
                   f"{some(r['matpower_only'])} | {some(r['neither'])} | {some(r['other_cut'])} |")
    out += ["", "Rows are branch rows of the case file, counted from 1. \"Only the slack bus left\": the",
            "outage cuts every other bus off, so there is nothing to solve; Kron reports all of them",
            "as cut off and MATPOWER cannot run a one-bus case.", "",
            "MATPOWER starts every outage from the solved base case, as Kron does. Started from the",
            "voltages stored in the case file it lands on a second, low-voltage solution for branch",
            "row 2492 of case2383wp (lowest voltage 0.38 pu, against 0.89 pu from the base case or a",
            "flat start): those stored voltages are up to 0.125 pu from the case's own solution.", ""]
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("reference")
    ap.add_argument("data")
    ap.add_argument("cases", nargs="*")
    ap.add_argument("--write", action="store_true")
    ap.add_argument("--store", action="store_true")
    ap.add_argument("--engine")
    ap.add_argument("--generators", action="store_true")
    a = ap.parse_args()
    rows = []
    for name in a.cases or CASES:
        ref = reference(a.reference, name + ("_gen" if a.generators else ""))
        if ref is None:
            print(f"{name}: no reference in {a.reference}, skipped", file=sys.stderr)
            continue
        if a.engine and a.generators:
            r = compare_cpp(a.engine, Path(a.data) / f"{name}.m", name, ref, generators=True)
            r["moved"] = slack_moves(Path(a.data) / f"{name}.m")
        elif a.engine:
            r = compare_cpp(a.engine, Path(a.data) / f"{name}.m", name, ref)
        else:
            text = (Path(a.data) / f"{name}.m").read_text()
            r = compare(text, name, ref, 1e-8)
            r["tight"] = compare(text, name, ref, 1e-10)["worst"]
        rows.append(r)
        print(f"{name:16s} {r['outages']:6d} outages  both {r['both']:6d}  worst {e(r['worst'])} "
              f"(row {r['worst_k']}), tight {e(r['tight'])}  slack only {r['slack_only']}  only Kron {len(r['kron_only'])}  only MATPOWER "
              f"{len(r['matpower_only'])}  neither {len(r['neither'])}  other cut "
              f"{len(r['other_cut'])}  [{r['seconds']:.0f} s]", file=sys.stderr, flush=True)
        if a.store and (a.generators or not a.engine) and r["buses"] <= SMALL:
            STORE.mkdir(parents=True, exist_ok=True)
            np.savez_compressed(STORE / (name + ("_gen" if a.generators else "") + ".npz"),
                                k=ref[0], success=ref[1], vm=ref[2])
    text = report_gen(rows) if a.generators else report_cpp(rows) if a.engine else report(rows)
    print(text)
    if a.write:
        doc = "VALIDATION_GEN.md" if a.generators else "VALIDATION_CPP.md" if a.engine else "VALIDATION_N1.md"
        (ROOT / "docs" / doc).write_text(text)


if __name__ == "__main__":
    main()
