"""Experiment O7: partial Euler products evaluated along a series whose partial sums tend to 1/2.

Step N uses the first N primes p_1=2, p_2=3, ... and the exponent s_N = N-th partial sum of a
chosen series (or s_N = 1/X_N when the partial sums X_N tend to 2), and evaluates

    P_N(s_N) = prod_{k<=N} (1 + p_k^{-s} + p_k^{-2s} + ...)  at s = s_N.

Two readings of a factor:
  * closed form  1/(1 - p^{-s})            (equals the geometric series when Re s > 0)
  * truncated    1 + p^{-s} + ... + p^{-Ks} (a finite geometric sum, defined for every s)

Shared harness: the subagent scripts import this module. See docs/O7-euler-products-along-series.md.
"""
from mpmath import mp, mpf, mpc, power, zeta, gamma, sin, pi, log, fabs, re, im, conj, inf

mp.dps = 30


def first_primes(n):
    """The first n primes."""
    out, c = [], 2
    while len(out) < n:
        if all(c % p for p in out if p * p <= c):
            out.append(c)
        c += 1
    return out


def partial_sums(terms):
    """Cumulative sums of a list of terms (as mpf/mpc)."""
    s, out = mpf(0), []
    for a in terms:
        s += a
        out.append(s)
    return out


def factor(p, s, K=None):
    """One Euler factor at s: closed form 1/(1-p^-s) if K is None, else 1+p^-s+...+p^-Ks.

    The closed form has a pole where p^-s = 1 (s = 2 pi i m / log p) and returns inf there."""
    x = power(p, -s)
    if K is None:
        d = 1 - x
        return inf if d == 0 else 1 / d
    return sum(power(x, j) for j in range(K + 1))


def partial_product(s, N, K=None, primes=None):
    """prod over the first N primes of factor(p, s, K)."""
    ps = primes if primes is not None else first_primes(N)
    out = mpf(1)
    for p in ps[:N]:
        out *= factor(p, s, K)
    return out


def lower_bound(s, N, primes=None):
    """A proved lower bound for |P_N(s)| (closed form), valid whenever no factor is a pole:
    |1/(1-x)| >= 1/(1+|x|) with |x| = p^-sigma, so |P_N(s)| >= prod 1/(1+p^-sigma) > 0."""
    ps = primes if primes is not None else first_primes(N)
    sigma = re(s)
    out = mpf(1)
    for p in ps[:N]:
        out /= 1 + power(p, -sigma)
    return out


def run_sequence(s_seq, K=None):
    """Evaluate P_N(s_N) for N = 1..len(s_seq). Returns a list of dict rows."""
    ps = first_primes(len(s_seq))
    rows = []
    for N, s in enumerate(s_seq, start=1):
        P = partial_product(s, N, K, ps)
        rows.append(dict(N=N, p=ps[N - 1], s=s, P=P,
                         absP=fabs(P) if P != inf else inf,
                         lb=lower_bound(s, N, ps) if K is None else None))
    return rows


def print_rows(rows, title=""):
    if title:
        print(title)
    print(f"{'N':>4} {'p_N':>6} {'s_N':>24} {'P_N(s_N)':>26} {'lower bound':>14}")
    for r in rows:
        lb = "" if r["lb"] is None else mp.nstr(r["lb"], 6)
        print(f"{r['N']:>4} {r['p']:>6} {mp.nstr(r['s'], 18):>24} {mp.nstr(r['P'], 15):>26} {lb:>14}")


def chi(s):
    """zeta(s) = chi(s) zeta(1-s):  chi(s) = 2^s pi^(s-1) sin(pi s / 2) Gamma(1-s)."""
    return power(2, s) * power(pi, s - 1) * sin(pi * s / 2) * gamma(1 - s)


def symmetrised(s, N, K=None, primes=None):
    """Gonek-type symmetrisation with a sharp cut at the first N primes:
    Z_N(s) = P_N(s) + chi(s) P_N(conj s).  Zeros with |chi(s)| = 1 only (P_N never vanishes)."""
    ps = primes if primes is not None else first_primes(N)
    return partial_product(s, N, K, ps) + chi(s) * partial_product(conj(s), N, K, ps)


def scan_t(sigma, N, T=60, step=0.01, K=None, f=None):
    """Scan t in (0, T] of |g(sigma + i t)| with g = P_N (default) or a given function f(s).
    Returns (global min, argmin, list of local minima (t, value))."""
    ps = first_primes(N)
    g = f if f is not None else (lambda s: partial_product(s, N, K, ps))
    ts = [step * k for k in range(1, int(T / step) + 1)]
    vals = [fabs(g(mpc(sigma, t))) for t in ts]
    mins = [(ts[i], vals[i]) for i in range(1, len(ts) - 1) if vals[i] < vals[i - 1] and vals[i] <= vals[i + 1]]
    i0 = min(range(len(vals)), key=lambda i: vals[i])
    return vals[i0], ts[i0], mins


def scan_series(s_seq, T=60, step=0.005):
    """The complex reading: at step N put s = s_N + i t and search t in (0, T] for a zero of P_N.

    A coarse numpy scan of log|P_N(s_N+it)| = -sum log|1 - p^-s_N e^{-it log p}| locates the minimum,
    mpmath refines it. Returns rows (N, p_N, s_N, t_min, |P_N| at t_min, proved lower bound)."""
    import numpy as np
    from mpmath import findroot, diff
    ps = first_primes(len(s_seq))
    ts = np.arange(step, T + step / 2, step)
    rows = []
    for N, s in enumerate(s_seq, start=1):
        sig = float(s)
        logabs = np.zeros_like(ts)
        for p in ps[:N]:
            logabs -= np.log(np.abs(1 - p ** -sig * np.exp(-1j * ts * np.log(p))))
        t0 = mpf(ts[int(np.argmin(logabs))])
        g = lambda t: log(fabs(partial_product(mpc(s, t), N, primes=ps)))
        try:
            t0 = findroot(lambda t: diff(g, t), t0, tol=1e-20)   # stationary point of log|P_N|
        except (ValueError, ZeroDivisionError):
            pass
        rows.append((N, ps[N - 1], s, t0, fabs(partial_product(mpc(s, t0), N, primes=ps)), lower_bound(s, N, ps)))
    return rows


if __name__ == "__main__":
    # The example from the request: 1/3 + 1/9 + 1/27 + ... = 1/2.
    N = 12
    s_seq = partial_sums([mpf(1) / 3 ** k for k in range(1, N + 1)])
    print_rows(run_sequence(s_seq), "series 1/3^k, real s = s_N (closed-form factors)")
    print_rows(run_sequence(s_seq, K=3), "\nseries 1/3^k, real s = s_N (factors truncated at p^-3s)")
    print("\nzeta(1/2) =", mp.nstr(zeta(mpf(1) / 2), 12), "  (negative; P_N(s_N) > 1 for every real s_N > 0)")

    # Step 1 written out literally: 1 + 2^-(1/3+it) + 2^-2(1/3+it) + ... summed term by term.
    t = pi / log(2)                       # where |1/(1 - 2^-(1/3+it))| is smallest
    s1 = mpc(mpf(1) / 3, t)
    literal = sum(power(2, -j * s1) for j in range(400))
    print("\nstep 1 at t = pi/log 2 =", mp.nstr(t, 8), ": sum of 400 terms =", mp.nstr(literal, 10),
          "  closed form =", mp.nstr(factor(2, s1), 10))

    print("\ncomplex reading: min over t in (0, 60] of |P_N(s_N + i t)|, series 1/3^k")
    print(f"{'N':>4} {'p_N':>5} {'s_N':>12} {'t at min':>12} {'min |P_N|':>14} {'lower bound':>14}")
    for N, p, s, t0, v, lb in scan_series(s_seq):
        print(f"{N:>4} {p:>5} {mp.nstr(s, 8):>12} {mp.nstr(t0, 8):>12} {mp.nstr(v, 8):>14} {mp.nstr(lb, 8):>14}")
    print("zeta zeros: 14.1347, 21.0220, 25.0109, 30.4249, 32.9351, 37.5862, 40.9187, 43.3271, 48.0052, 49.7738")
