"""Reproduction of Connes-Consani-Moscovici, "Zeta Spectral Triples", arXiv:2511.22755, at smaller size:
the Weil quadratic form restricted to test functions supported on a short log-interval
(docs/O1-weil-form-experiment.md).  f in L^2[-L/2, L/2], basis phi_j(u) = L^(-1/2) exp(2 pi i j u / L), |j| <= n.
  QW(f) = sum over zeros rho = 1/2 + i gamma of  fhat(gamma) * conj(fhat(conj gamma)),   fhat(r) = int f(u) e^{iru} du,
computed WITHOUT zeros from the explicit formula (poles, primes p^k <= e^L, archimedean term).
If RH holds QW(f) = sum_gamma |fhat(gamma)|^2 >= 0."""
import sys, pathlib, math
import mpmath as mp
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))

def prime_powers(X):
    """[(n, Lambda(n))] for prime powers n <= X."""
    out = []
    for p in range(2, int(X) + 1):
        if all(p % d for d in range(2, int(p ** 0.5) + 1)):
            q = p
            while q <= X: out.append((q, mp.log(p))); q *= p
    return out

def weil_matrix(L, n, dps=40):
    """(2n+1)x(2n+1) real symmetric matrix of QW in the basis phi_{-n..n}, from the arithmetic side."""
    mp.mp.dps = dps
    L = mp.mpf(L); om = lambda j: 2 * mp.pi * j / L
    w = lambda u: mp.exp(-u / 2) / (1 - mp.exp(-2 * u))
    def w1(u):                                   # w(u) - 1/(2u), smooth on [0, L]
        with mp.workdps(2 * dps + 10):
            return +((2 * u * mp.exp(-u / 2) + mp.expm1(-2 * u)) / (-2 * u * mp.expm1(-2 * u))) if u else mp.mpf(1) / 4
    pts = mp.linspace(0, L, 4 * n + 9)
    pp = [(mp.log(q), lam / mp.sqrt(q)) for q, lam in prime_powers(mp.exp(L) * (1 + mp.mpf(10) ** (-dps + 5)))]
    S, P, D, C = {}, {}, {}, {}
    for a in list(range(0, n + 1)) + list(range(-n, 0)):
        if a >= 0:
            S[a] = mp.quad(lambda u: mp.sin(om(a) * u) * w(u), pts) if a else mp.mpf(0)
            P[a] = mp.fsum(c * mp.sin(om(a) * u) for u, c in pp)
            # D = int_0^L [e^{-2u}/u - 2(1-u/L)cos(om u) w(u)] du + E1(2L), with w = 1/(2u) + w1 split off analytically:
            # int_0^L (e^{-2u}-1)/u = -(gamma + log 2L + E1(2L));  int_0^L (1-cos(om u))/u = gamma + log(om L) - Ci(om L)
            x = om(a) * L
            D[a] = (-(mp.euler + mp.log(2 * L)) + ((mp.euler + mp.log(x) - mp.ci(x)) if a else 1)
                    - mp.quad(lambda u: 2 * (1 - u / L) * mp.cos(om(a) * u) * w1(u), pts))
            C[a] = mp.fsum(c * 2 * (1 - u / L) * mp.cos(om(a) * u) for u, c in pp)
        else:
            S[a], P[a], D[a], C[a] = -S[-a], -P[-a], D[-a], C[-a]
    apl = {j: 2 * (-1) ** j * mp.sinh(L / 4) / (mp.sqrt(L) * mp.mpc(0.5, om(j))) for j in range(-n, n + 1)}
    Q = mp.matrix(2 * n + 1)
    for j in range(-n, n + 1):
        for k in range(-n, n + 1):
            pole = 2 * (apl[j] * apl[k]).real
            if j == k: v = pole - C[j] - mp.log(mp.pi) + D[j]
            else: v = pole - (-1) ** (j - k) * ((P[k] - P[j]) + (S[k] - S[j])) / (mp.pi * (j - k))
            Q[j + n, k + n] = v
    return Q

def fhat_basis(L, j, r):
    x = (r + 2 * mp.pi * j / L) * L / 2
    return mp.sqrt(L) * (mp.sin(x) / x if x != 0 else mp.mpf(1))

def zero_side(L, n, zeros):
    """Truncated sum over the given positive ordinates (and their negatives); converges like log T / T."""
    L = mp.mpf(L); Q = mp.matrix(2 * n + 1)
    for g in zeros:
        for s in (1, -1):
            v = [fhat_basis(L, j, s * mp.mpf(g)) for j in range(-n, n + 1)]
            for a in range(2 * n + 1):
                for b in range(2 * n + 1): Q[a, b] += v[a] * v[b]
    return Q

def minimal_vector(Q):
    E, V = mp.eigsy(Q)
    i = min(range(len(E)), key=lambda k: E[k])
    return E[i], [V[k, i] for k in range(Q.rows)], sorted(E)

def fhat_zeros(L, n, c, rmax, step=0.05):
    """Real zeros in (0, rmax) of fhat(r) = sum c_j fhat_j(r) (sign changes on a grid, then refined)."""
    L = mp.mpf(L); F = lambda r: mp.fsum(c[j + n] * fhat_basis(L, j, r) for j in range(-n, n + 1))
    out = []; r = mp.mpf(step) / 2; prev = F(r)
    while r < rmax:
        r2 = r + step; cur = F(r2)
        if prev * cur < 0: out.append(mp.findroot(F, (r, r2), solver="anderson"))
        r, prev = r2, cur
    return out

def experiment(X=14, n=20, dps=50, rmax=None, show=10):
    L = mp.log(X); Q = weil_matrix(L, n, dps)
    lam, c, spec = minimal_vector(Q)
    par = max(abs(c[n + j] - c[n - j]) for j in range(n + 1))
    rmax = rmax or float(2 * mp.pi * n / L)
    zs = fhat_zeros(L, n, c, rmax)
    true = [mp.zetazero(k).imag for k in range(1, show + 1)]
    return dict(L=L, lam_min=lam, lam_next=spec[1], lam_max=spec[-1], even_defect=par, zeros=zs, true=true)

def zero_operator(L, n, c):
    """fhat_c(r) = (2/sqrt L) sin(rL/2) * sum_j w_j / (r - d_j),  d_j = -2 pi j / L,  w_j = (-1)^j c_j.
    The roots of sum_j w_j/(r - d_j) are the eigenvalues, on the hyperplane w-perp, of  M = (I - e w^T / (w^T e)) D,
    D = diag(d_j), e = (1,..,1).  M is the transpose of the perturbed scaling operator D' of
    Connes-Consani-Moscovici, which is self-adjoint for the inner product T = Q - eps_min (see ccm_selfadjoint_check),
    so the eigenvalues are real.  Returns (number of negative w_j, eigenvalues of M without the trivial 0)."""
    L = mp.mpf(L); m = 2 * n + 1
    w = [(-1) ** j * c[j + n] for j in range(-n, n + 1)]; d = [-2 * mp.pi * j / L for j in range(-n, n + 1)]
    sw = mp.fsum(w); M = mp.matrix(m)
    for i in range(m):
        for k in range(m): M[i, k] = ((1 if i == k else 0) - w[k] / sw) * d[k]
    E = list(mp.eig(M, left=False, right=False))
    E.remove(min(E, key=abs))                       # the eigenvalue 0 of M belonging to the left vector w
    if w[n] < 0: w = [-x for x in w]
    return sum(1 for x in w if x < 0), E

def ccm_selfadjoint_check(L, n, Q):
    """Connes-Consani-Moscovici, arXiv:2511.22755, section 5.2 (after Connes-van Suijlekom), checked on our matrix.
    In their gauge tau = S Q S, S = diag((-1)^j) (interval [0, L] instead of [-L/2, L/2]):
      (a) tau_ij = (b_i - b_j)/(i - j), so  D tau - tau D = |beta><eta| - |eta><beta|,  D = diag(j), eta = (1,..,1);
      (b) with T = tau - eps_min >= 0, T xi = 0, <eta|xi> = 1:  T D xi = -beta, and D' = D - |D xi><eta| satisfies
          T D' = (T D')^T, i.e. D' is self-adjoint for the positive semi-definite inner product <f, g>_T = f^T T g.
    Hence the spectrum of D' on E_N / C xi is real - unconditionally, given a simple even minimal eigenvector.
    Returns (rank-2 defect of the commutator, defect of T D xi = -beta, asymmetry of T D', min eigenvalue of T)."""
    fro = lambda A: mp.sqrt(mp.fsum(x * x for x in A))
    m = 2 * n + 1; S = mp.diag([(-1) ** j for j in range(-n, n + 1)]); tau = S * Q * S
    lam, c, spec = minimal_vector(tau)
    eta = mp.matrix([1] * m); xi = mp.matrix(c); xi = xi / (eta.T * xi)[0]
    D = mp.diag(list(range(-n, n + 1))); T = tau - lam * mp.eye(m)
    beta = -(T * D * xi)
    C = D * tau - tau * D
    d1 = fro(C - (beta * eta.T - eta * beta.T)) / fro(C)
    b_direct = mp.matrix([C[i, n] for i in range(m)]); b_direct = b_direct - b_direct[n] * eta   # C[i,j] = b_i - b_j
    d2 = fro(b_direct - beta) / fro(beta)
    Dp = D - (D * xi) * eta.T; M = T * Dp
    d3 = fro(M - M.T) / fro(M)
    return d1, d2, d3, min(mp.eigsy(T, eigvals_only=True))

def offline_perturbation(L, n, g0, delta):
    """Matrix change when the on-line pair +-g0 (each counted twice, as a 'double zero') is replaced by the
    quadruple +-g0 +- i*delta, i.e. zeros 1/2 -+ delta + i g0 and conjugates.  Entries: sum fhat_j(g) fhat_k(g)."""
    L = mp.mpf(L); P = mp.matrix(2 * n + 1)
    def sinc(z): return mp.sin(z) / z if z != 0 else mp.mpf(1)
    def v(g): return [mp.sqrt(L) * sinc((g + 2 * mp.pi * j / L) * L / 2) for j in range(-n, n + 1)]
    terms = [(mp.mpc(s1 * g0, s2 * delta), 1) for s1 in (1, -1) for s2 in (1, -1)] + [(mp.mpc(s1 * g0, 0), -2) for s1 in (1, -1)]
    for g, wt in terms:
        vec = v(g)
        for a_ in range(2 * n + 1):
            for b_ in range(2 * n + 1): P[a_, b_] += wt * (vec[a_] * vec[b_]).real
    return P

def offline_experiment(X=14, n=10, dps=50, cases=((1, "1e-6"), (1, "1e-10"), (1, "1e-14"), (5, "1e-6"), (30, "1e-2"), (30, "1e-6"))):
    """Smallest eigenvalue of (true Weil matrix) + (perturbation moving zero number idx off the line by delta)."""
    L = mp.log(X); Q = weil_matrix(L, n, dps); base = minimal_vector(Q)[0]; out = []
    for idx, d in cases:
        g0 = mp.zetazero(idx).imag
        out.append((idx, d, minimal_vector(Q + offline_perturbation(L, n, g0, mp.mpf(d)))[0]))
    return base, out

if __name__ == "__main__":
    import zeros_data
    mp.mp.dps = 30
    L = mp.log(14); n = 3
    A = weil_matrix(L, n, 30); B = zero_side(L, n, zeros_data.load(1000))
    print("arithmetic side vs sum over 1000 zeros, max |difference| (expected ~1e-3 from the tail):",
          mp.nstr(max(abs(A[i, j] - B[i, j]) for i in range(2 * n + 1) for j in range(2 * n + 1)), 3))
    for X, n in ((14, 10), (14, 20), (14, 30), (6, 20)):
        r = experiment(X, n, dps=60)
        print(f"primes <= {X - 1}, L = log {X}, dimension {2 * n + 1}: smallest eigenvalue {mp.nstr(r['lam_min'], 4)}, "
              f"next {mp.nstr(r['lam_next'], 4)}, largest {mp.nstr(r['lam_max'], 4)}, even defect {mp.nstr(r['even_defect'], 2)}")
        for k, g in enumerate(r["true"]):
            z = min(r["zeros"], key=lambda t: abs(t - g)) if r["zeros"] else mp.nan
            print(f"   gamma_{k + 1} = {mp.nstr(g, 12)}   nearest zero of fhat_min: {mp.nstr(z, 12)}   error {mp.nstr(abs(z - g), 3)}")
    L = mp.log(14)
    for n in (10, 20):
        Q = weil_matrix(L, n, 60); lam, c, _ = minimal_vector(Q); neg, E = zero_operator(L, n, c)
        tol = mp.mpf(10) ** -30; pos = sorted(z.real for z in E if z.real > 0)
        print(f"zero operator, dimension {2 * n}: weights of negative sign {neg} of {2 * n + 1}; "
              f"eigenvalues with |Im| > 1e-30: {sum(1 for z in E if abs(z.imag) > tol)}")
        print("   positive eigenvalues:", [mp.nstr(z, 9) for z in pos])
    base, out = offline_experiment()
    print(f"off-line calibration, primes <= 13, dimension 21: unperturbed smallest eigenvalue {mp.nstr(base, 4)}")
    for idx, d, lam in out:
        print(f"   zero #{idx} moved off the line by delta = {d}: smallest eigenvalue {mp.nstr(lam, 4)}")
