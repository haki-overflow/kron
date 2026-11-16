"""The C++ program (`kron`) against the Python engine and MATPOWER's stored answers.

Needs the built program: build/kron, or the path in the environment variable KRON_BIN.
Without it these tests are skipped (the CI builds it first, so there they always run)."""
import io
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools"))
import formats  # noqa: E402
import gridcore  # noqa: E402
import n1  # noqa: E402
import validate_n1 as v  # noqa: E402

DATA = Path(__file__).parent / "data"
KRON = Path(os.environ.get("KRON_BIN", ROOT / "build" / "kron"))
pytestmark = pytest.mark.skipif(not KRON.exists(), reason=f"{KRON} is not built")
CASES = sorted(f.stem for f in v.STORE.glob("*.npz") if not f.stem.endswith("_gen"))
NO_SOLUTION = {"case57": 1, "case300": 19}


def run(*args):
    return subprocess.run([str(KRON), *map(str, args)], capture_output=True, text=True)


def python_tables(name):
    c = formats.read_case(f"{name}.m", (DATA / f"{name}.m").read_text())
    b, l, probs, _ = gridcore.prep_case(c["bus"], c["lines"], dict(
        base=c["base"], taps=True, shunts=True, qlim=False))
    assert probs == []
    return b, l, c["base"]


@pytest.mark.parametrize("name", CASES)
def test_the_reader_gives_the_python_readers_tables(name):
    out = run("dump", DATA / f"{name}.m")
    assert out.returncode == 0, out.stderr
    head, rest = out.stdout.split("bus\n", 1)
    bus_txt, br_txt = rest.split("branch\n", 1)
    bus, br = (pd.read_csv(io.StringIO(t), float_precision="round_trip") for t in (bus_txt, br_txt))
    b, l, base = python_tables(name)
    assert f"base_mva,{base:.17g}" in head
    assert list(bus["num"]) == list(b["Num"]) and list(bus["type"]) == list(b["Type"])
    hold = (b["Type"] != "PQ").to_numpy()
    assert np.array_equal(bus["vset"].to_numpy()[hold], b["V"].to_numpy(float)[hold])
    for mine, theirs in (("pg", "Pg"), ("qg", "Qg"), ("pd", "Pd"), ("qd", "Qd"), ("gs", "Gs"),
                         ("bs", "Bs")):
        assert np.allclose(bus[mine], b[theirs].to_numpy(float), rtol=1e-15, atol=0), mine
    assert list(br["from"]) == list(l["From"]) and list(br["to"]) == list(l["To"])
    for mine, theirs in (("r", "R"), ("x", "X"), ("b", "B"), ("tap", "Tap"),
                         ("shift_deg", "Shift"), ("rate", "Rate"), ("in_service", "InService")):
        assert np.array_equal(br[mine].to_numpy(float), l[theirs].to_numpy(float)), mine


@pytest.mark.parametrize("name", CASES)
def test_every_outage_has_matpowers_verdict_and_voltages(name):
    r = v.compare_cpp(KRON, DATA / f"{name}.m", name, v.stored(name))
    assert r["kron_only"] == [] and r["matpower_only"] == [] and r["other_cut"] == []
    assert len(r["neither"]) == NO_SOLUTION.get(name, 0)
    assert r["both"] + r["slack_only"] + len(r["neither"]) == r["outages"]
    assert r["worst"] < 1e-8 and r["base"] < 1e-8


@pytest.mark.parametrize("name", ["case30", "case118", "case300"])
def test_the_results_table_is_the_python_engines(name, tmp_path):
    out = run("n1", DATA / f"{name}.m", "--out", tmp_path / "r.csv", "--top", 0)
    assert out.returncode == 0, out.stderr
    mine = pd.read_csv(tmp_path / "r.csv")
    b, l, base = python_tables(name)
    grid, names = n1.Grid(b, l, False), n1.branch_names(l)
    assert len(mine) == len(l)
    for k, row in mine.iterrows():
        try:
            status, viol, vmin, at, loss, _, over, _, lost, _ = grid.row(k, 0.95, 1.10, base, names)
        except Exception:
            assert row["status"] == "NO SOLUTION"
            continue
        assert row["status"] == status
        assert row["violations"] == viol and row["overloads"] == over
        assert abs(row["min_v_pu"] - vmin) < 1e-4
        assert abs(row["loss_mw"] / base - loss) < 1e-4
        assert abs(row["lost_load_mw"] - lost) < 1e-3
        # the bus with the lowest voltage: the same one, unless another is within rounding of it
        if row["min_v_bus"] != b["Num"].iloc[at - 1]:
            V = grid.outage(k)[0]
            other = int(np.flatnonzero(b["Num"].to_numpy() == row["min_v_bus"])[0])
            assert abs(V[other] - V[at - 1]) < 1e-6


def test_the_answers_do_not_depend_on_the_number_of_threads(tmp_path):
    files = []
    for threads in (1, 2, 4):
        d = tmp_path / str(threads)
        d.mkdir()
        out = run("n1", DATA / "case300.m", "--threads", threads, "--voltages", d,
                  "--out", d / "r.csv", "--top", 0)
        assert out.returncode == 0, out.stderr
        files.append(((d / "case300.1.vm.f64").read_bytes(), (d / "case300.1.meta.csv").read_text(),
                      (d / "r.csv").read_text()))
    assert files[0] == files[1] == files[2]


def test_the_three_ways_of_solving_an_outage_agree(tmp_path):
    vms = []
    for steps in (12, 1, 0):
        d = tmp_path / str(steps)
        d.mkdir()
        assert run("n1", DATA / "case118.m", "--base-steps", steps, "--voltages", d,
                   "--top", 0).returncode == 0
        vms.append(np.fromfile(d / "case118.1.vm.f64"))
    for other in vms[1:]:
        assert np.array_equal(np.isnan(vms[0]), np.isnan(other))
        assert np.nanmax(np.abs(vms[0] - other)) < 1e-9


def test_plain_words_for_a_file_that_is_not_a_case(tmp_path):
    bad = tmp_path / "notes.m"
    bad.write_text("hello")
    out = run("n1", bad)
    assert out.returncode == 2 and "is this a MATPOWER case file?" in out.stderr
    out = run("n1", tmp_path / "missing.m")
    assert out.returncode == 2 and "Cannot open" in out.stderr
    assert run("version").stdout.startswith("kron ")


def test_the_python_wrapper_returns_the_table_and_the_voltages():
    sys.path.insert(0, str(ROOT))
    import kron
    os.environ["KRON_BIN"] = str(KRON)
    table, vm = kron.n1(DATA / "case118.m", threads=2, voltages=True)
    assert len(table) == 186 and vm.shape == (186, 118)
    assert (table["status"] == "ISLANDED").sum() == 9 and (table["status"] == "OK").sum() == 177
    cut = table.loc[table["status"] == "ISLANDED", "buses_cut_off"].to_numpy()
    assert np.array_equal(np.isnan(vm).sum(axis=1)[table["status"] == "ISLANDED"], cut)
    with pytest.raises(RuntimeError, match="Cannot open"):
        kron.n1(DATA / "missing.m")


@pytest.mark.parametrize("name", ["case118", "case300"])
def test_new_violations_are_those_the_base_case_does_not_have(name):
    sys.path.insert(0, str(ROOT))
    import kron
    os.environ["KRON_BIN"] = str(KRON)
    table, vm = kron.n1(DATA / f"{name}.m", voltages=True)
    base = v.stored(name)[2][0]                                  # MATPOWER's base case
    outside = lambda x: (x < 0.95) | (x > 1.10)                  # noqa: E731 (NaN is neither)
    solved = (table["status"] != "NO SOLUTION").to_numpy()
    assert np.array_equal(table["violations"].to_numpy(float)[solved], outside(vm[solved]).sum(axis=1))
    assert np.array_equal(table["new_violations"].to_numpy(float)[solved],
                          (outside(vm[solved]) & ~outside(base)).sum(axis=1))
    assert (table["new_overloads"].to_numpy(float)[solved] <= table["overloads"].to_numpy(float)[solved]).all()
    assert outside(base).any() and (table["new_violations"] < table["violations"]).any()


def test_problems_with_the_data_are_named_without_the_usage_text(tmp_path):
    text = (DATA / "case9.m").read_text()
    twice = tmp_path / "twice.m"
    twice.write_text(text.replace("mpc.bus = [", "mpc.bus = [\n\t1\t1\t0\t0\t0\t0\t1\t1\t0\t345\t1\t1.1\t0.9;", 1))
    out = run("n1", twice)
    assert out.returncode == 2 and out.stderr.strip() == "kron: Bus number 1 appears more than once in mpc.bus."
    nan = tmp_path / "nan.m"
    nan.write_text(text.replace("\t0.085\t", "\tNaN\t", 1))
    out = run("n1", nan)
    assert out.returncode == 2 and "not a finite number" in out.stderr and "--threads" not in out.stderr
    out = run("n1", DATA / "case9.m", "--nonsense")
    assert out.returncode == 2 and "Unknown option --nonsense" in out.stderr and "--threads" in out.stderr


def test_an_outage_without_a_solution_is_given_up_early():
    out = run("n1", DATA / "case300.m", "--threads", 1, "--top", 0)
    work = [line for line in out.stdout.splitlines() if line.startswith("work:")][0]
    per_outage = float(work.split(" and ")[1].split()[0])        # new factorisations per outage
    assert "no load-flow solution           19" in out.stdout
    assert per_outage < 1.6                                      # 2.2 before the stall test


def test_the_report_page_carries_the_results(tmp_path):
    import json
    import re
    page = tmp_path / "report.html"
    out = run("n1", DATA / "case300.m", "--report", page, "--out", tmp_path / "r.csv", "--top", 0)
    assert out.returncode == 0, out.stderr
    html = page.read_text()
    assert "/*KRON_DATA*/" not in html and html.startswith("<!doctype html>")
    data = json.loads(re.search(r"const D = (\{.*?\});\n", html, re.S).group(1))
    table = pd.read_csv(tmp_path / "r.csv")
    assert data["case"] == "case300" and data["buses"] == 300 and len(data["row"]) == len(table) == 411
    codes = {"OK": 0, "ISLANDED": 1, "NO SOLUTION": 2}
    assert data["status"] == [codes[x] for x in table["status"]]
    solved = (table["status"] != "NO SOLUTION").to_numpy()
    assert np.array_equal(np.array(data["new_viol"])[solved], table["new_violations"].to_numpy(float)[solved])
    assert np.allclose(np.array(data["lost"])[solved], table["lost_load_mw"].to_numpy(float)[solved], atol=0.01)
    assert data["row"] == list(table["branch_row"])


def test_the_quick_way_writes_the_report_and_the_results_beside_the_case(tmp_path):
    case = tmp_path / "mygrid.m"
    case.write_text((DATA / "case30.m").read_text())
    out = run(case, "--no-open")
    assert out.returncode == 0, out.stderr
    assert (tmp_path / "mygrid.n1.html").read_text().startswith("<!doctype html>")
    table = pd.read_csv(tmp_path / "mygrid.n1.csv")       # the quick way takes generators out too
    assert list(table["element"]) == ["branch"] * 41 + ["generator"] * 6
    out = run(tmp_path / "missing.m", "--no-open")           # nothing is left behind
    assert out.returncode == 2 and "Cannot open" in out.stderr
    assert sorted(p.name for p in tmp_path.iterdir()) == ["mygrid.m", "mygrid.n1.csv", "mygrid.n1.html"]


def test_bus_numbers_that_are_not_whole_numbers_are_refused(tmp_path):
    text = (DATA / "case9.m").read_text()
    for name, bad in (("nan", "NaN"), ("half", "1.5"), ("huge", "99999999999")):
        f = tmp_path / f"{name}.m"
        f.write_text(text.replace("mpc.bus = [\n\t1\t3", f"mpc.bus = [\n\t{bad}\t3", 1))
        out = run("n1", f)
        assert out.returncode == 2 and "not a whole number below 2,147,483,648" in out.stderr, name


def test_a_long_case_name_and_wrong_limits(tmp_path):
    import json
    import re
    long = tmp_path / "long.m"
    long.write_text((DATA / "case9.m").read_text().replace("function mpc = case9", "function mpc = " + "x" * 400, 1))
    assert run("n1", long, "--report", tmp_path / "r.html", "--top", 0).returncode == 0
    data = json.loads(re.search(r"const D = (\{.*?\});\n", (tmp_path / "r.html").read_text(), re.S).group(1))
    assert data["case"] == "x" * 400
    out = run("n1", DATA / "case9.m", "--vmin", 1.2, "--vmax", 0.9)
    assert out.returncode == 2 and "--vmin must be below --vmax" in out.stderr
    out = run("n1", DATA / "case9.m", "--threads", 100000, "--top", 0)
    assert out.returncode == 0 and "on 100000 thread" not in out.stdout


def test_a_quick_run_that_fails_leaves_no_empty_report(tmp_path):
    case = tmp_path / "heavy.m"
    case.write_text((DATA / "case9.m").read_text().replace("\t90\t30\t", "\t90000\t30000\t", 1))
    out = run(case, "--no-open")
    assert out.returncode == 2 and "base case has no load-flow solution" in out.stderr
    assert [p.name for p in tmp_path.iterdir()] == ["heavy.m"]


# ------------------------------------------------------------------ generator outages
GEN_NO_SOLUTION = {"case39": 1, "case300": 7}      # outages MATPOWER does not solve either


@pytest.mark.parametrize("name", CASES)
def test_every_generator_outage_has_matpowers_verdict_and_voltages(name):
    r = v.compare_cpp(KRON, DATA / f"{name}.m", name, v.stored(name + "_gen"), generators=True)
    assert r["kron_only"] == [] and r["matpower_only"] == [] and r["other_cut"] == []
    assert len(r["neither"]) == GEN_NO_SOLUTION.get(name, 0)
    assert r["both"] + len(r["neither"]) == r["outages"] > 0
    assert r["worst"] < 1e-8


def test_generator_outages_in_the_table_and_the_report(tmp_path):
    import json
    import re
    out = run("n1", DATA / "case118.m", "--generators", "--out", tmp_path / "r.csv",
              "--report", tmp_path / "r.html", "--top", 0)
    assert out.returncode == 0 and "generators: 54 outages" in out.stdout
    table = pd.read_csv(tmp_path / "r.csv")
    assert list(table["element"]) == ["branch"] * 186 + ["generator"] * 54
    gens = table[table["element"] == "generator"]
    assert gens["to_bus"].isna().all() and (gens["buses_cut_off"] == 0).all()
    assert 69 in set(gens["from_bus"])                       # the slack bus's own generator
    data = json.loads(re.search(r"const D = (\{.*?\});\n", (tmp_path / "r.html").read_text(), re.S).group(1))
    assert data["kind"] == [0] * 186 + [1] * 54 and data["from"][186:] == list(gens["from_bus"])
    plain = run("n1", DATA / "case118.m", "--out", tmp_path / "p.csv", "--top", 0)
    assert "generators:" not in plain.stdout                 # only on request
    pd.testing.assert_frame_equal(pd.read_csv(tmp_path / "p.csv"),
                                  table[table["element"] == "branch"].reset_index(drop=True),
                                  check_dtype=False)


def test_generator_outages_do_not_depend_on_the_number_of_threads(tmp_path):
    files = []
    for threads in (1, 3):
        d = tmp_path / str(threads)
        d.mkdir()
        assert run("n1", DATA / "case300.m", "--generators", "--threads", threads, "--voltages", d,
                   "--top", 0).returncode == 0
        files.append((d / "case300_gen.1.vm.f64").read_bytes())
    assert files[0] == files[1]


def test_the_python_wrapper_with_generators():
    sys.path.insert(0, str(ROOT))
    import kron
    os.environ["KRON_BIN"] = str(KRON)
    table, vm = kron.n1(DATA / "case118.m", voltages=True, generators=True)
    assert len(table) == 240 and vm.shape == (240, 118)
    ref = v.stored("case118_gen")[2][1:]                     # MATPOWER, generator outages
    assert np.abs(vm[186:] - ref).max() < 1e-8
