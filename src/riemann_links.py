"""Numerical checks for docs/R8-riemann-other-works.md (links between Riemann's other
writings and the files of this repository).  Sanity checks only, not proofs."""
import mpmath as mp
import weil_form as wf


def h(u):
    """Riemann's 1859 Gaussian combination: h(u) = (pi/2) u^2 (2 pi u^2 - 3) exp(-pi u^2)."""
    return mp.pi / 2 * u * u * (2 * mp.pi * u * u - 3) * mp.exp(-mp.pi * u * u)


def k(u):
    """k(u) = u^(1/2) sum_{n>=1} h(n u); then Xi(z) = 4 * int k(e^x) e^{-izx} dx and k(u) = k(1/u)."""
    s, n = mp.mpf(0), 1
    while n * u <= 14:
        s += h(n * u); n += 1
    return mp.sqrt(u) * s


def Xi(z):
    s = mp.mpf(1) / 2 + 1j * z
    return s * (s - 1) / 2 * mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s)


def k_transform(z):
    return mp.quad(lambda x: k(mp.exp(x)) * mp.exp(-1j * z * x), mp.linspace(-8, 8, 33))


def k_versus_minimal(X=14, n=10, dps=50):
    """Cut k(e^x) off to [-L/2, L/2], L = log X, project on the cosine basis of weil_form,
    and compare with the minimal eigenvector of the truncated Weil form."""
    mp.mp.dps = dps
    L = mp.log(X)
    Q = wf.weil_matrix(L, n, dps); lam, c, _ = wf.minimal_vector(Q)
    pts = mp.linspace(-L / 2, L / 2, 4 * n + 9)
    K = lambda x: k(mp.exp(x))
    kap = [mp.quad(lambda x: K(x) * mp.cos(2 * mp.pi * j * x / L), pts) / mp.sqrt(L) for j in range(-n, n + 1)]
    nk = mp.sqrt(mp.fsum(x * x for x in kap)); kap = [x / nk for x in kap]
    dot = abs(mp.fsum(a * b for a, b in zip(kap, c)))
    ray = mp.fsum(kap[i] * Q[i, j] * kap[j] for i in range(2 * n + 1) for j in range(2 * n + 1))
    zs = wf.fhat_zeros(L, n, kap, float(2 * mp.pi * n / L))
    errs = [abs(min(zs, key=lambda t: abs(t - mp.zetazero(m).imag)) - mp.zetazero(m).imag) for m in (1, 2)]
    return dict(lam_min=lam, overlap=dot, rayleigh=ray, zero_errors=errs)


def nachlass_f(s):
    """Riemann's Nachlass function (Siegel 1932, section 3):
    f(s) = int_{0 <- 1} x^{-s} e^{pi i x^2} / (e^{pi i x} - e^{-pi i x}) dx,
    path through 1/2 from upper right to lower left (direction -e^{pi i/4})."""
    w = mp.exp(1j * mp.pi / 4)
    def g(u):
        x = mp.mpf(1) / 2 + w * u
        return x ** (-s) * mp.exp(1j * mp.pi * x * x) / (mp.exp(1j * mp.pi * x) - mp.exp(-1j * mp.pi * x)) * w
    return -mp.quad(g, [-8, -4, -2, -1, 0, 1, 2, 4, 8])


def nachlass_check(t):
    """On the critical line: pi^{-s/2} Gamma(s/2) zeta(s) = Re( 2 pi^{-s/2} Gamma(s/2) f(s) )."""
    s = mp.mpf(1) / 2 + 1j * t
    lhs = mp.pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s)
    phi = 2 * mp.pi ** (-s / 2) * mp.gamma(s / 2) * nachlass_f(s)
    return lhs, phi


def riemann_zero_sum():
    """Riemann's Nachlass value sum over zeros 1/(gamma^2+1/4) = 2 + euler - log(4 pi) (sum over
    gamma>0; equals sum over all rho of Re 1/rho).  Riemann's figure (per Siegel): 0.0230957089..."""
    return 1 + mp.euler / 2 - mp.log(4 * mp.pi) / 2


if __name__ == "__main__":
    mp.mp.dps = 40
    for z in (0, 5):
        print("z =", z, " 4*FT k =", mp.nstr(4 * k_transform(z), 12), " Xi =", mp.nstr(Xi(z), 12))
    print("k(2)-k(1/2) =", mp.nstr(k(mp.mpf(2)) - k(mp.mpf(1) / 2), 5))
    mp.mp.dps = 30
    for t in (5, 20, 30):
        a, b = nachlass_check(t); print("t =", t, " Lambda =", mp.nstr(a.real, 12), " phi =", mp.nstr(b, 12))
    z = mp.findroot(nachlass_f, mp.mpc(-1.5, 22.4)); print("a zero of f:", mp.nstr(z, 10))
    print("zero sum closed form:", mp.nstr(riemann_zero_sum(), 12),
          " partial sum:", mp.nstr(mp.fsum(1 / (mp.zetazero(n).imag ** 2 + 0.25) for n in range(1, 301)), 8), "(300 zeros)")
    for n in (8, 10):
        r = k_versus_minimal(14, n, 50)
        print("n =", n, {a: (mp.nstr(b, 6) if not isinstance(b, list) else [mp.nstr(x, 3) for x in b]) for a, b in r.items()})
