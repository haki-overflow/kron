"""Prototype for docs/DESIGN.md: can an outage be solved with no new factorisation at all?

Every Newton step of an outage is taken with the base-case factors plus a low-rank
correction for the outage; n1's normal path is the fallback when that converges too
slowly. Prints, per case, how many outages need no new factorisation, how many steps
they take, and that the answers are the same as n1's.

    python bench/prototype_no_refactor.py MATPOWER_DATA_DIR
"""
import sys, time
ROOT = __import__("pathlib").Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT / "tools")); sys.path.insert(0, str(ROOT))
import numpy as np, validate_n1 as v, n1
from pathlib import Path

class Fast(n1.Grid):
    MAXC, SLOW = 12, 0.5
    stats = None
    def newton(self, Y, Yd, V, th, S0, free, warm=False, first=False):
        if not (warm and first and self.lu0 is not None):
            return super().newton(Y, Yd, V, th, S0, free, warm, first)
        ang, mag, jac = self.ang, self.mag, self.jac
        V0, th0 = V.copy(), th.copy()
        E = np.exp(1j * th); Vc = V * E; I = Y @ Vc
        J = jac.values(Yd, Vc, E, I, free)
        d = J - self.J0; nz = np.flatnonzero(d)
        M, ij = np.unique(np.r_[jac.kr[nz], jac.kc[nz]], return_inverse=True); m = len(M)
        if m > n1.LOW_RANK:
            self.stats["big"] += 1
            return super().newton(Y, Yd, V0, th0, S0, free, warm, first)
        D = np.zeros((m, m)); D[ij[:len(nz)], ij[len(nz):]] = d[nz]
        R = np.zeros((jac.N, m)); R[M, np.arange(m)] = 1.0
        Z = self.lu0.solve(R) if m else R
        try: K = np.linalg.solve(np.eye(m) + D @ Z[M], D) if m else None
        except np.linalg.LinAlgError:
            return super().newton(Y, Yd, V0, th0, S0, free, warm, first)
        last = np.inf
        for it in range(self.MAXC):
            E = np.exp(1j * th); Vc = V * E; mis = Vc * np.conj(Y @ Vc) - S0
            f = np.where(free, np.r_[mis.real[ang], mis.imag[mag]], 0.0)
            err = np.abs(f).max(initial=0)
            if err < n1.TOL:
                self.stats["its"].append(it); return V, th, True
            if not np.isfinite(err) or (it >= 2 and err > self.SLOW * last): break
            last = err
            rhs = np.empty(jac.N); rhs[jac.pos] = f
            y = self.lu0.solve(rhs)
            if m: y = y - Z @ (K @ y[M])
            dx = y[jac.pos]
            th[ang] -= dx[:len(ang)]; V[mag] -= dx[len(ang):]
        self.stats["fallback"] += 1
        return super().newton(Y, Yd, V0, th0, S0, free, warm, first)

D_ = Path(sys.argv[1])
for name, step in (("case118", 1), ("case300", 1), ("case1354pegase", 1), ("case2869pegase", 1), ("case9241pegase", 8)):
    txt = (D_ / f"{name}.m").read_text()
    c = v.formats.read_case(f"{name}.m", txt)
    b, l, probs, _ = v.gridcore.prep_case(c["bus"], c["lines"], dict(base=c["base"], taps=True, shunts=True, qlim=False))
    ks = range(0, len(l), step)
    old = n1.Grid(b, l, False); t = time.perf_counter(); A = {}
    for k in ks:
        try: A[k] = old.outage(k)[0]
        except Exception: A[k] = None
    t_old = time.perf_counter() - t
    new = Fast(b, l, False); new.stats = dict(its=[], fallback=0, big=0); t = time.perf_counter(); B = {}
    for k in ks:
        try: B[k] = new.outage(k)[0]
        except Exception: B[k] = None
    t_new = time.perf_counter() - t
    same = all((A[k] is None) == (B[k] is None) for k in ks)
    dv = max((np.abs(A[k] - B[k]).max() for k in ks if A[k] is not None and B[k] is not None), default=0)
    its = np.array(new.stats["its"]); n = len(ks)
    print(f"{name}: {n} outages | now {t_old/n*1e3:.2f} ms, prototype {t_new/n*1e3:.2f} ms | no new factorisation: {len(its)/n*100:.1f}% "
          f"(steps mean {its.mean():.1f}, 90% <= {int(np.percentile(its, 90))}, max {its.max()}) | fell back {new.stats['fallback']}, too many slots {new.stats['big']} | same verdicts {same}, max dV {dv:.1e}")
