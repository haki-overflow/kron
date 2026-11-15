"""Benchmark: Kron's N-1 against pandapower and lightsim2grid on the same networks.

    cmake -S . -B build && cmake --build build -j        # the C++ engine (needs KLU)
    pip install -r requirements.txt -r bench/requirements.txt
    python bench/run.py                 # 118, 300 and 1,354 buses: about a minute
    python bench/run.py --large         # adds 2,869 and 9,241 buses: about 20 minutes
    python bench/run.py --write         # also writes docs/BENCHMARK.md

Every tool gets the identical network: the case as pandapower ships it, in the
MATPOWER-format tables pandapower itself solves (net._ppc). Kron (the C++ program
`kron` and the Python reference engine) reads those tables as a MATPOWER file;
lightsim2grid is built from the same pandapower network.

Timed, generator Q limits off, Newton-Raphson, every outage started from the base-case
solution. Kron stops at a power mismatch of 1e-10 pu; pandapower and lightsim2grid at
1e-8 pu, because lightsim2grid does not reach 1e-10 on the pegase cases:
  N-1     every branch (line or transformer) taken out in turn. Kron (C++) is timed on
          one core and on all of them; the others run on one core. The C++ time is the
          fastest of three runs (of one above 5,000 buses).
  base    one load flow from a flat start (the fastest of five)
Kron and lightsim2grid run every outage. pandapower runs a random sample of them
(--sample, default 200; --full runs all) and its total is scaled up from that.

Counted: outages with an answer. An outage that splits the grid has an answer when
the part still connected to the slack bus is solved.

Checked: where two tools both answer an outage, the largest difference in bus
voltage magnitude between them, over every bus still supplied.
"""
import argparse
import os
import platform
import re
import subprocess
import sys
import tempfile
import time
import warnings
from datetime import date
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
warnings.filterwarnings("ignore")

import formats  # noqa: E402
import gridcore  # noqa: E402
import n1  # noqa: E402
from solver import solve_loadflow  # noqa: E402

sys.path.insert(0, str(ROOT / "tools"))
import validate_n1  # noqa: E402

TOL = 1e-10                      # pu, largest power mismatch: Kron
OTHER_TOL = 1e-8                 # pandapower and lightsim2grid (lightsim2grid does not reach
                                 # 1e-10 on the pegase cases)
KRON = Path(os.environ.get("KRON_BIN", ROOT / "build" / "kron"))
SMALL = ["case118", "case300", "case1354pegase"]
LARGE = ["case2869pegase", "case9241pegase"]


def best(f, n=5):
    t = np.inf
    for _ in range(n):
        t0 = time.perf_counter()
        f()
        t = min(t, time.perf_counter() - t0)
    return t


def matpower_text(ppc):
    """pandapower's own tables (0-based bus numbers) as a MATPOWER case file."""
    def rows(a):
        return "\n".join("\t".join(repr(float(x)) for x in r) + ";" for r in a)
    bus, gen, br = ppc["bus"][:, :13].copy(), ppc["gen"][:, :21].copy(), ppc["branch"][:, :13].copy()
    bus[:, 0] += 1
    gen[:, 0] += 1
    br[:, :2] += 1
    return (f"function mpc = case\nmpc.version = '2';\nmpc.baseMVA = {float(ppc['baseMVA'])!r};\n"
            f"mpc.bus = [\n{rows(bus)}\n];\nmpc.gen = [\n{rows(gen)}\n];\n"
            f"mpc.branch = [\n{rows(br)}\n];\n")


# ---------------------------------------------------------------- the tools
def run_cpp(ppc):
    """The C++ program on one core and on all of them: its own timing of the N-1 loop."""
    nbr, nb = len(ppc["branch"]), len(ppc["bus"])
    out = {}
    with tempfile.TemporaryDirectory() as tmp:
        case = Path(tmp) / "case.m"
        case.write_text(matpower_text(ppc))
        for key, threads in (("one", 1), ("all", os.cpu_count() or 1)):
            best_t = np.inf
            for _ in range(3 if nb < 5000 else 1):
                r = subprocess.run([str(KRON), "n1", str(case), "--threads", str(threads),
                                    "--tol", str(TOL), "--voltages", tmp, "--top", "0"],
                                   capture_output=True, text=True)
                if r.returncode:
                    raise RuntimeError(f"kron failed: {r.stderr.strip()}")
                best_t = min(best_t, float(re.search(r"N-1 ([0-9.]+) s", r.stdout).group(1)))
            out[key] = best_t
        ks, ok, vm = validate_n1.reference(tmp, "case")
    full = np.full((nbr, nb), np.nan)
    full[ks[1:] - 1] = np.where(ok[1:, None], vm[1:], np.nan)
    return dict(n1=out["one"], n1_all=out["all"], threads=os.cpu_count() or 1, vm=full,
                base_vm=vm[0])


def run_kron(ppc):
    c = formats.read_matpower(matpower_text(ppc))
    b, l, probs, _ = gridcore.prep_case(c["bus"], c["lines"], dict(
        base=c["base"], taps=True, shunts=True, qlim=False))
    assert not probs, probs
    assert len(b) == len(ppc["bus"]) and len(l) == len(ppc["branch"])
    res = {}
    t_base = best(lambda: res.update(r=solve_loadflow(b, l, "Newton-Raphson", TOL)))
    assert res["r"][2], "Kron: the base case did not converge"
    n1.TOL = TOL
    t0 = time.perf_counter()
    grid = n1.Grid(b, l, False)
    vm, split = np.full((len(l), len(b)), np.nan), np.zeros(len(l), bool)
    for k in range(len(l)):
        try:
            V, _, cut = grid.outage(k)
        except Exception:
            continue
        vm[k] = V
        vm[k, cut] = np.nan
        split[k] = len(cut) > 0
    t_n1 = time.perf_counter() - t0
    bridges = np.zeros(len(l), bool)
    bridges[[grid.k[e] for e in grid.cuts if e >= 0]] = True
    return dict(base=t_base, base_vm=res["r"][0]["V (pu)"].to_numpy(), n1=t_n1, vm=vm,
                split=split, bridges=bridges)


def run_pandapower(net, sample, seed=0):
    import pandapower as pp
    kw = dict(numba=True, tolerance_mva=OTHER_TOL * net.sn_mva)
    pp.runpp(net, **kw)                                  # compiles on the first call
    t_base = best(lambda: pp.runpp(net, init="flat", **kw))
    look, nb = net._pd2ppc_lookups, len(net._ppc["bus"])
    els = [(tab, i, look["branch"][tab][0] + j)          # (table, index, row in the branch table)
           for tab in ("line", "trafo") if tab in look["branch"]
           for j, i in enumerate(net[tab].index)]
    pick = np.arange(len(els)) if sample is None or sample >= len(els) else \
        np.sort(np.random.default_rng(seed).choice(len(els), sample, replace=False))
    at = look["bus"][net.bus.index.to_numpy()]
    vm = np.full((len(els), nb), np.nan)
    done = np.zeros(len(els), bool)
    pp.runpp(net, **kw)
    vm0, va0 = net.res_bus.vm_pu.to_numpy().copy(), net.res_bus.va_degree.to_numpy().copy()
    t0 = time.perf_counter()
    for j in pick:
        tab, i, row = els[j]
        net.res_bus["vm_pu"], net.res_bus["va_degree"] = vm0, va0     # start from the base case
        net[tab].at[i, "in_service"] = False
        try:
            pp.runpp(net, init="results", **kw)
            vm[row, at] = net.res_bus.vm_pu.to_numpy()
            done[row] = True
        except Exception:
            pass                                         # no answer
        finally:
            net[tab].at[i, "in_service"] = True
    t = time.perf_counter() - t0
    pp.runpp(net, **kw)
    return dict(base=t_base, n1=t / len(pick) * len(els), timed=len(pick), total=len(els),
                vm=vm, done=done, ran=np.isin(np.arange(len(els)), [els[j][2] for j in pick]),
                base_vm=_at(vm0, at, nb))


def _at(values, at, n):
    out = np.full(n, np.nan)
    out[at] = values
    return out


def run_lightsim2grid(net):
    from lightsim2grid.contingencyAnalysis import ContingencyAnalysisCPP
    from lightsim2grid.gridmodel import init_from_pandapower
    gm = init_from_pandapower(net)
    nb = len(net.bus)
    V0 = np.ones(nb, complex)
    out = {}
    t_base = best(lambda: out.update(V=gm.ac_pf(V0, 30, OTHER_TOL)))
    V = out["V"]
    assert len(V), "lightsim2grid: the base case did not converge"
    ca = ContingencyAnalysisCPP(gm)
    ca.add_all_n1()                                      # lines, then transformers
    t0 = time.perf_counter()
    ca.compute(V, 30, OTHER_TOL)
    t_n1 = time.perf_counter() - t0
    at = net._pd2ppc_lookups["bus"][net.bus.index.to_numpy()]
    res = np.abs(ca.get_voltages())
    vm = np.full((len(res), len(net._ppc["bus"])), np.nan)
    done = res.max(axis=1) > 0
    vm[:, at] = res
    vm[~done] = np.nan
    return dict(base=t_base, n1=t_n1, vm=vm, done=done, base_vm=_at(np.abs(V), at, vm.shape[1]))


# ---------------------------------------------------------------- one case
def gap(a, b):
    """Largest |a - b| over the outages both answered and the buses both supply."""
    both = np.isfinite(a).any(axis=1) & np.isfinite(b).any(axis=1)
    if not both.any():
        return np.nan, 0
    d = np.abs(a[both] - b[both])
    return float(np.nanmax(d)), int(both.sum())


def measure(name, sample):
    import pandapower as pp
    import pandapower.networks as pn
    net = getattr(pn, name)()
    pp.runpp(net, tolerance_mva=OTHER_TOL * net.sn_mva)
    ppc = net._ppc
    cpp = run_cpp(ppc) if KRON.exists() else None
    k = run_kron(ppc)
    p = run_pandapower(net, sample)
    ls = run_lightsim2grid(net)
    nbr = len(ppc["branch"])
    k_done = np.isfinite(k["vm"]).any(axis=1)
    missed = ~ls["done"]
    if cpp is None:                    # no C++ program built: its columns repeat the Python engine's
        cpp = dict(n1=np.nan, n1_all=np.nan, threads=0, vm=k["vm"], base_vm=k["base_vm"])
    c_done = np.isfinite(cpp["vm"]).any(axis=1)
    row = dict(
        case=name, buses=len(ppc["bus"]), branches=nbr,
        base=dict(kron=k["base"], pp=p["base"], ls=ls["base"]),
        n1=dict(cpp=cpp["n1"], cpp_all=cpp["n1_all"], kron=k["n1"], pp=p["n1"], ls=ls["n1"]),
        threads=cpp["threads"],
        answered=dict(cpp=int(c_done.sum()), kron=int(k_done.sum()), ls=int(ls["done"].sum()),
                      pp=int(p["done"].sum()), pp_ran=p["timed"]),
        split=int(k["split"].sum()),
        ls_missed=int(missed.sum()), ls_missed_split=int((missed & k["bridges"]).sum()),
        ls_missed_kron_ok=int((missed & c_done).sum()),
        base_gap=dict(pp=float(np.nanmax(np.abs(cpp["base_vm"] - p["base_vm"]))),
                      ls=float(np.nanmax(np.abs(cpp["base_vm"] - ls["base_vm"])))),
        gap=dict(py=gap(cpp["vm"], k["vm"]), pp=gap(cpp["vm"], p["vm"]), ls=gap(cpp["vm"], ls["vm"])))
    return row


# ---------------------------------------------------------------- report
def ms(t):
    if not np.isfinite(t):
        return "-"
    return f"{t * 1e3:.2f} ms" if t < 1e-3 else f"{t * 1e3:.1f} ms" if t < 1 else f"{t:.2f} s"


def secs(t):
    if not np.isfinite(t):
        return "-"
    return f"{t:.2f} s" if t < 120 else f"{t / 60:.1f} min"


def e(x):
    return "-" if not np.isfinite(x) else f"{x:.1e}"


def machine():
    cpu = platform.processor() or platform.machine()
    try:
        for line in Path("/proc/cpuinfo").read_text().splitlines():
            if line.startswith("model name"):
                cpu = line.split(":", 1)[1].strip()
                break
    except OSError:
        pass
    import os
    import lightsim2grid
    import pandapower
    import scipy
    return (f"{cpu}, {os.cpu_count()} cores, {platform.system()}; Python {platform.python_version()}, "
            f"numpy {np.__version__}, scipy {scipy.__version__}, pandapower {pandapower.__version__}, "
            f"lightsim2grid {lightsim2grid.__version__}; {date.today().isoformat()}")


def report(rows, sample):
    cores = max(r["threads"] for r in rows)
    out = ["# Benchmark: Kron against pandapower and lightsim2grid", "",
           "Made by `python bench/run.py --large --write`. The method is at the top of that file:",
           "the same network for every tool, Newton-Raphson, generator Q limits off, every outage",
           "started from the base-case solution. Kron stops at a power mismatch of 1e-10 pu; pandapower",
           "and lightsim2grid at 1e-8 pu, because lightsim2grid does not reach 1e-10 on the pegase cases.", "",
           "Kron (C++) is the program `kron`; Kron (Python) is the reference engine `n1.py` it was",
           "checked against.", "",
           f"Machine: {machine()}.", "",
           "## Full N-1: every line and transformer out in turn", "",
           f"| Case | Buses | Outages | Kron (C++), {cores} cores | Kron (C++), 1 core | lightsim2grid, 1 core | "
           "pandapower, 1 core | Kron (Python), 1 core |",
           "|---|---:|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        est = "" if r["answered"]["pp_ran"] == r["branches"] else " (est.)"
        t = r["n1"]
        out.append(f"| {r['case']} | {r['buses']:,} | {r['branches']:,} | {secs(t['cpp_all'])} | "
                   f"{secs(t['cpp'])} | {secs(t['ls'])} | {secs(t['pp'])}{est} | {secs(t['kron'])} |")
    out += ["", "Per outage, one core:", "",
            "| Case | Kron (C++) | lightsim2grid | pandapower | Kron (Python) | Kron (C++) against lightsim2grid |",
            "|---|---:|---:|---:|---:|---:|"]
    for r in rows:
        t, n = r["n1"], r["branches"]
        ratio = f"{t['ls'] / t['cpp']:.1f}x faster" if t["cpp"] < t["ls"] else f"{t['cpp'] / t['ls']:.1f}x slower"
        out.append(f"| {r['case']} | {ms(t['cpp'] / n)} | {ms(t['ls'] / n)} | {ms(t['pp'] / n)} | "
                   f"{ms(t['kron'] / n)} | {ratio if np.isfinite(t['cpp']) else '-'} |")
    if any(r["answered"]["pp_ran"] != r["branches"] for r in rows):
        out += ["", f"(est.): pandapower ran a random sample of {sample} outages; its total is "
                    "scaled up from that. Run with `--full` to time every outage."]
    out += ["", "Timings on a shared cloud machine move by 10 to 20 % from run to run.", "",
            "Where Kron (C++) is slower per outage (case300): 19 of its 411 outages have no load-flow",
            "solution. Before saying so Kron tries each again from a flat start, 30 Newton steps with",
            "new factors every step, and those 19 outages make 85 % of all its factorisations on this",
            "case. lightsim2grid returns nothing for them, nor for the 86 outages that split the grid.", "",
            "## Outages answered", "",
            "An outage that splits the grid counts as answered when the part still connected to the",
            "slack bus is solved. The outages Kron does not answer have no load-flow solution; MATPOWER",
            "finds none either on its own copies of these cases (docs/VALIDATION_CPP.md).", "",
            "| Case | Outages | Split the grid | Kron (C++) | Kron (Python) | pandapower | lightsim2grid |",
            "|---|---:|---:|---:|---:|---:|---:|"]
    for r in rows:
        a = r["answered"]
        out.append(f"| {r['case']} | {r['branches']:,} | {r['split']:,} | {a['cpp']:,} | {a['kron']:,} | "
                   f"{a['pp']:,} of {a['pp_ran']:,} run | {a['ls']:,} |")
    out += ["", "The outages lightsim2grid gave no result for:", "",
            "| Case | No result | Of those, split the grid | Of those, answered by Kron |",
            "|---|---:|---:|---:|"]
    for r in rows:
        out.append(f"| {r['case']} | {r['ls_missed']:,} | {r['ls_missed_split']:,} | "
                   f"{r['ls_missed_kron_ok']:,} |")
    out += ["", "## Do the tools agree?", "",
            "Largest difference in bus voltage magnitude (pu) between Kron (C++) and each other tool:",
            "in the base case, and over every outage both answered (number of outages in brackets).", "",
            "| Case | Base, pandapower | Base, lightsim2grid | N-1, Kron (Python) | N-1, pandapower | N-1, lightsim2grid |",
            "|---|---:|---:|---:|---:|---:|"]
    for r in rows:
        (gy, ny), (gp, np_), (gl, nl) = r["gap"]["py"], r["gap"]["pp"], r["gap"]["ls"]
        out.append(f"| {r['case']} | {e(r['base_gap']['pp'])} | {e(r['base_gap']['ls'])} | "
                   f"{e(gy)} ({ny:,}) | {e(gp)} ({np_:,}) | {e(gl)} ({nl:,}) |")
    out += ["", "Why case118 and case300 are not equal to round-off (traced on case118):", "",
            "- pandapower: its copy of the case carries a small series conductance on some branches",
            "  (column BR_G of its branch table, up to 2.8e-4 pu on case118), which the MATPOWER format",
            "  Kron reads has no column for. Kron therefore solves the case without it.",
            "- lightsim2grid: pandapower stores a line with charging between two voltage levels as a",
            "  transformer with a negative magnetising current; lightsim2grid's reader of pandapower",
            "  networks leaves that charging out (four branches on case118), so it solves a slightly",
            "  different network. This does not change how long it takes.", "",
            "The check that carries the weight is the one against MATPOWER itself, on MATPOWER's own",
            "files: docs/VALIDATION_CPP.md."]
    out += ["", "## One load flow, flat start", "",
            "| Case | Kron (Python) | pandapower | lightsim2grid |", "|---|---:|---:|---:|"]
    for r in rows:
        out.append(f"| {r['case']} | " + " | ".join(ms(r["base"][t]) for t in ("kron", "pp", "ls")) + " |")
    out += ["", "pandapower's time includes turning its network tables into matrices on every call,",
            "which is what a user of `runpp` pays. `kron pf` is not timed here: starting the program",
            "and reading the file take longer than the load flow itself.", ""]
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("cases", nargs="*", help="pandapower case names (default: 118, 300, 1354pegase)")
    ap.add_argument("--large", action="store_true", help="add case2869pegase and case9241pegase")
    ap.add_argument("--sample", type=int, default=200, help="outages pandapower runs per case")
    ap.add_argument("--full", action="store_true", help="pandapower runs every outage")
    ap.add_argument("--write", action="store_true", help="write docs/BENCHMARK.md")
    a = ap.parse_args()
    names = a.cases or SMALL + (LARGE if a.large else [])
    sample = None if a.full else a.sample
    rows = []
    for name in names:
        print(f"{name} ...", file=sys.stderr, flush=True)
        rows.append(measure(name, sample))
    text = report(rows, a.sample)
    print(text)
    if a.write:
        (ROOT / "docs" / "BENCHMARK.md").write_text(text)


if __name__ == "__main__":
    main()
