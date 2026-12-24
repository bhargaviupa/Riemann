"""A self-adjoint matrix whose eigenvalues are the zeros of Gonek's model zeta_X in a window,
and the condition under which it exists.  See docs/O6-operator-from-gonek-model.md.

Zeros of zeta_X(1/2+it):  F_X(t)/2 = pi/2 (mod pi)   ("a-levels")
Companion spectrum:       F_X(t)/2 = 0    (mod pi)   ("b-levels")
with F_X(t)/2 = theta(t) - f_X(t).  If F_X is increasing the two sets interlace, and then
    H = diag(b) + v v^T   (a real symmetric matrix, v explicit)
has exactly the a-levels as eigenvalues.  If F_X decreases somewhere, interlacing can fail and
some v_k^2 comes out negative: no such self-adjoint matrix exists.
Sanity-level numerics only; nothing here bears on zeta itself.
"""
import math
import numpy as np
from scipy.optimize import brentq
import gonek_checks as gk


def theta(t):
    """Riemann-Siegel theta, asymptotic series (error < 1e-9 for t > 30)."""
    return t / 2 * np.log(t / (2 * math.pi * math.e)) - math.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)


class Model:
    def __init__(self, X, fejer=False):
        if fejer:   # weights Lambda(n)(1 - log n/log Y)/log n, Y = X^2: a non-negative kernel
            L = 2 * math.log(X)
            W = [(math.log(n), lp * (1 - math.log(n) / L) / math.log(n))
                 for n, lp in gk.prime_powers(int(X * X))]
        else:
            W = gk.weights(X)
        self.ln = np.array([a for a, _ in W])
        self.amp = np.array([w * math.exp(-a / 2) for a, w in W])   # Lambda_X(n)/(sqrt n log n)

    def half_phase(self, t):
        t = np.atleast_1d(np.asarray(t, float))
        return theta(t) - self._sum(t, np.sin, self.amp)

    def _sum(self, t, fn, amp, chunk=200):
        return np.concatenate([fn(np.outer(t[i:i + chunk], self.ln)) @ amp
                               for i in range(0, len(t), chunk)])

    def half_phase_deriv(self, t):
        t = np.atleast_1d(np.asarray(t, float))
        return 0.5 * np.log(t / (2 * math.pi)) - self._sum(t, np.cos, self.amp * self.ln)

    def levels(self, T1, T2, step=0.004):
        """(a-levels, b-levels) in [T1, T2]: zeros of cos and of sin of the half phase."""
        t = np.arange(T1, T2, step)
        h = self.half_phase(t)
        out = []
        for g in (np.cos(h), np.sin(h)):
            f = (lambda x, c=(g is not None and len(out) == 0):
                 float(np.cos(self.half_phase(x))[0]) if c else float(np.sin(self.half_phase(x))[0]))
            idx = np.nonzero(g[:-1] * g[1:] < 0)[0]
            out.append(np.array([brentq(f, t[i], t[i + 1], xtol=1e-12) for i in idx]))
        return out[0], out[1]


def interlace(a, b):
    """Trim to b_1 < a_1 < b_2 < ... < b_N < a_N if the sets interlace; else return None."""
    a = a[a > b[0]]
    n = min(len(a), len(b))
    a, b = a[:n], b[:n]
    ok = np.all(b < a) and np.all(a[:-1] < b[1:])
    return (a, b) if ok else None


def rank_one_weights(a, b):
    """w_k with  prod(a_j - z)/prod(b_j - z) = 1 + sum w_k/(b_k - z);  H = diag(b) + sqrt(w)sqrt(w)^T."""
    w = np.empty(len(b))
    for k in range(len(b)):
        num = np.prod((a - b[k]) / np.where(np.arange(len(b)) == k, 1.0, b - b[k]))
        w[k] = num
    return w


def build(X, T1, T2, fejer=False):
    m = Model(X, fejer)
    a, b = m.levels(T1, T2)
    pair = interlace(a, b)
    tgrid = np.arange(T1, T2, 0.004)
    dmin = float(m.half_phase_deriv(tgrid).min())
    if pair is None:
        return dict(X=X, n_a=len(a), n_b=len(b), interlaced=False, min_deriv=dmin)
    a, b = pair
    w = rank_one_weights(a, b)
    res = dict(X=X, n_a=len(a), n_b=len(b), interlaced=True, min_deriv=dmin, min_weight=float(w.min()))
    if w.min() > 0:
        v = np.sqrt(w)
        H = np.diag(b) + np.outer(v, v)
        ev = np.linalg.eigvalsh(H)
        res.update(H=H, levels=a, max_eig_error=float(abs(ev - a).max()),
                   weight_vs_density=float(np.median(w[2:-2] * m.half_phase_deriv(b[2:-2]))))
    return res


if __name__ == "__main__":
    from mpmath import zetazero
    T1, T2 = 100.0, 160.0
    true = np.array([float(zetazero(k).imag) for k in range(30, 62)])
    true = true[(true > T1) & (true < T2)]
    print("window [%g, %g], %d zeros of zeta" % (T1, T2, len(true)))
    for fejer in (False, True):
        print('Fejer weights' if fejer else 'Gonek weights')
        for X in (2, 10, 30, 100, 300):
            r = build(X, T1, T2, fejer)
            line = "X=%5d  levels a/b = %d/%d  min F'/2 = %+.3f  interlace=%s" % (
                X, r["n_a"], r["n_b"], r["min_deriv"], r["interlaced"])
            if r.get("H") is not None:
                lv = r["levels"]
                near = max(abs(lv - true[np.argmin(abs(true[:, None] - lv[None, :]), axis=0)]))
                line += "  min weight=%.3f  |eig(H)-zeros of model|<=%.1e  model vs zeta<=%.3f  w*F'/2=%.3f" % (
                    r["min_weight"], r["max_eig_error"], near, r["weight_vs_density"])
            elif r["interlaced"]:
                line += "  min weight=%.3f (negative: no self-adjoint matrix)" % r["min_weight"]
            print(line)
